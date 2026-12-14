library(shiny)
library(bslib)
library(taxodist)
library(ggplot2)
library(ggrepel)
library(DT)
library(shiny.i18n)

# Fail fast instead of retrying a slow or unreachable server for long.
options(taxodist.max_tries = 2L, shiny.maxRequestSize = 5 * 1024^2)

# Load the bundled caches only when they were built (by build_cache.R) with the
# installed taxodist version, so data parsed by an older version is never
# served. R/resolution.R and R/examples.R are sourced automatically by Shiny.
local({
  info_file <- "lineage-cache.dcf"
  cache_file <- "lineage-cache.rds"
  memo_file <- "resolution-cache.rds"
  if (!file.exists(info_file)) return()
  info <- read.dcf(info_file)
  if (!identical(unname(info[1, "taxodist_version"]), as.character(packageVersion("taxodist")))) {
    message("Ignoring caches built with taxodist ", info[1, "taxodist_version"],
            "; run build_cache.R to rebuild them.")
    return()
  }
  if (file.exists(cache_file)) {
    tryCatch(
      suppressMessages(load_cache(cache_file)),
      error = function(e) warning("Could not load the bundled lineage cache: ", conditionMessage(e))
    )
  }
  if (file.exists(memo_file)) {
    tryCatch(
      load_resolution_memo(memo_file),
      error = function(e) warning("Could not load the bundled resolution cache: ", conditionMessage(e))
    )
  }
})

# ── Limits of the web app ─────────────────────────────────────────────────────
MAX_MATRIX_TAXA <- 50L
MAX_GROUP_TAXA <- 30L
MAX_CANDIDATES <- 50L
MAX_COVERAGE_TAXA <- 100L
MAX_FILTER_TAXA <- 100L
MAX_DISTINCT_TAXA <- 100L      # all taxa of the samples and the master list
MAX_DISTINCT_SAMPLES <- 30L
MAX_BUNDLE_TABLE_TAXA <- 100L
MAX_BUNDLE_PLOT_TAXA <- 150L
MAX_COMPARE_TAXA <- 50L        # names resolved in every compared source
MAX_COMMUNITY_TAXA <- 100L     # all taxa of the samples and the pool
MAX_COMMUNITY_SAMPLES <- 30L
MAX_COMMUNITY_TEXT <- 200000L  # characters of a pasted table
SES_ITERATIONS <- c(99L, 199L, 499L, 999L)
SWAP_MAX_ITER <- 99L           # the independent swap is much slower than the pool model
SWAP_MIN <- 200L               # swaps per random community: twice the presences,
SWAP_MAX <- 500L               # within these bounds
COMPARE_PERMUTATIONS <- c(0L, 99L, 499L, 999L)
SHALLOW_LINEAGE_GUIDE <- 25L
NODE_LABEL_LIMIT <- 25L
SERVER_CHECK_SECONDS <- 60

LANGUAGES <- c("English" = "en", "Português" = "pt", "Español" = "es",
               "Français" = "fr", "Deutsch" = "de")

`%or%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

# Taxonomic sources (see taxodist::taxo_sources()); names are proper names
# and are not translated.
SOURCE_CHOICES <- stats::setNames(SOURCE_IDS, vapply(SOURCE_IDS, function(s) source_info(s)$name, character(1)))

# ── Translations ──────────────────────────────────────────────────────────────
# The Translator is used only to build the static UI (with usei18n(), the
# browser translates those strings). It is never switched to another language,
# because it is shared by every session. Server-side text uses
# translate_text() with the language of each session.
i18n <- Translator$new(translation_json_path = "translation.json")
i18n$set_translation_language("en")

# i18n$t() wraps text in a <span> for usei18n(); attributes such as
# placeholders cannot hold markup, so they get the plain English text (the
# language observer in the server replaces it with the session's language).
i18n_plain <- function(key) gsub("<.*?>", "", as.character(i18n$t(key)))

TRANSLATIONS <- local({
  raw <- jsonlite::read_json("translation.json", simplifyVector = FALSE)
  languages <- unlist(raw$languages)
  keys <- vapply(raw$translation, function(entry) entry$en, character(1))
  stats::setNames(lapply(languages, function(lang) {
    stats::setNames(vapply(raw$translation, function(entry) {
      value <- entry[[lang]]
      if (is.null(value) || !nzchar(value)) entry$en else value
    }, character(1)), keys)
  }), languages)
})

translate_text <- function(key, lang = "en") {
  table <- TRANSLATIONS[[lang]]
  if (is.null(table)) return(key)
  value <- table[key]
  if (is.na(value)) key else unname(value)
}

# ── Distance metrics ──────────────────────────────────────────────────────────
METRICS <- c("reciprocal", "path", "wu_palmer", "ranked")

METRIC_LABELS <- c(
  reciprocal = "Reciprocal (1 / MRCA depth)",
  path       = "Path length (edges)",
  wu_palmer  = "Wu–Palmer dissimilarity",
  ranked     = "Ranked (Linnaean steps)"
)

METRIC_FORMULAS <- c(
  reciprocal = "d = 1 / h, where h is the depth of the most recent common ancestor (MRCA). Identical lineages have d = 0.",
  path       = "d = dA + dB − 2h: the number of edges between the two taxa in the classification (dA, dB: lineage depths; h: MRCA depth).",
  wu_palmer  = "d = 1 − 2h / (dA + dB): the Wu–Palmer dissimilarity, between 0 and 1, which corrects for how finely each lineage is resolved.",
  ranked     = "d = half the path length counted on the standard ranks only (kingdom, phylum, class, order, family, genus, species): 1 for congeneric taxa, 2 for confamilial taxa, and so on (Clarke & Warwick steps)."
)

metric_choices <- function(t = identity) {
  stats::setNames(METRICS, vapply(METRICS, function(m) t(METRIC_LABELS[[m]]), character(1)))
}

# Metric name of a bundle, from its portable description.
metric_of_bundle <- function(bundle) {
  map <- c(inverse_mrca_depth = "reciprocal", path_length = "path",
           wu_palmer = "wu_palmer", ranked_path_length = "ranked")
  name <- bundle$metric$name
  if (is.character(name) && length(name) == 1L && name %in% names(map)) map[[name]] else NA_character_
}

# ── Server availability (shared by all sessions, checked at most once a minute
# for each source)
SERVER_STATE <- new.env(parent = emptyenv())
# options(taxodist_app.offline = TRUE) simulates unreachable servers (used by
# the tests; only cached names can then be resolved).
if (isTRUE(getOption("taxodist_app.offline"))) {
  for (source in SOURCE_IDS) {
    SERVER_STATE[[source]] <- list(up = FALSE, checked = as.POSIXct("2999-01-01", tz = "UTC"))
  }
  rm(source)
}

# One light request: is the source answering?
# A light request per source (a small record of a well-known taxon).
SOURCE_PINGS <- c(
  ncbi = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?db=taxonomy&retmode=json",
  gbif = "https://api.gbif.org/v1/dataset/d7dddbf4-2cf0-4f39-9b2a-bb099caae36c",
  col = "https://api.checklistbank.org/dataset/3LR",
  worms = "https://www.marinespecies.org/rest/AphiaRecordByAphiaID/2",
  itis = "https://services.itis.gov/?wt=json&rows=1&fl=tsn&q=tsn:180092",
  inat = "https://api.inaturalist.org/v1/taxa/43584?only_id=true",
  pbdb = "https://paleobiodb.org/data1.2/taxa/single.json?id=txn:38613",
  gtdb = "https://gtdb-api.ecogenomic.org/taxonomy/partial/g__Escherichia",
  irmng = "https://www.irmng.org/rest/AphiaRecordByIRMNG_ID/1206683",
  bold = "https://v4.boldsystems.org/index.php/API_Tax/TaxonSearch?taxName=Homo&fuzzy=false",
  wikidata = "https://www.wikidata.org/w/api.php?action=wbgetentities&ids=Q35255&format=json&props=labels"
)

# Status 200 of a request answered within three seconds.
ping_ok <- function(url, body = NULL) {
  handle <- curl::new_handle(timeout = 3, followlocation = TRUE)
  if (!is.null(body)) {
    curl::handle_setopt(handle, customrequest = "POST", postfields = body)
    curl::handle_setheaders(handle, "Content-Type" = "application/json")
  }
  identical(as.integer(curl::curl_fetch_memory(url, handle = handle)$status_code), 200L)
}

check_source <- function(source) {
  switch(source,
    taxonomicon = isTRUE(taxonomicon_available(timeout = 3)),
    ott = ping_ok("https://api.opentreeoflife.org/v3/taxonomy/about", body = "{}"),
    if (source %in% names(SOURCE_PINGS)) ping_ok(SOURCE_PINGS[[source]]) else FALSE
  )
}

source_up <- function(source = DEFAULT_SOURCE, force = FALSE) {
  state <- SERVER_STATE[[source]]
  if (!force && !is.null(state) &&
      as.numeric(difftime(Sys.time(), state$checked, units = "secs")) < SERVER_CHECK_SECONDS) {
    return(state$up)
  }
  if (isTRUE(getOption("taxodist_app.offline"))) return(FALSE)
  up <- isTRUE(tryCatch(check_source(source), error = function(e) FALSE))
  SERVER_STATE[[source]] <- list(up = up, checked = Sys.time())
  up
}

taxonomicon_up <- function(force = FALSE) source_up("taxonomicon", force)

# Process-wide memo of source comparisons (public taxonomy only), keyed by the
# taxa, the sources, the metric and the permutations.
COMPARE_MEMO <- new.env(parent = emptyenv())
COMPARE_MEMO_MAX <- 200L

# ── Helpers ───────────────────────────────────────────────────────────────────

parse_taxa_input <- function(text) {
  if (is.null(text)) return(character(0))
  taxa <- unlist(strsplit(text, "[,\n;]"))
  taxa <- normalize_name(taxa)
  taxa <- taxa[nchar(taxa) > 0]
  unique(taxa)
}

detect_separator <- function(path) {
  first_line <- readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8")
  count <- function(pattern) lengths(regmatches(first_line, gregexpr(pattern, first_line)))
  if (length(first_line) && count(";") > count(",")) ";" else ","
}

read_taxa_csv <- function(path) {
  separator <- detect_separator(path)

  with_header <- tryCatch(
    read.table(
      path,
      header = TRUE,
      sep = separator,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM",
      quote = "\"",
      comment.char = ""
    ),
    error = function(e) NULL
  )

  accepted_headers <- c("taxon", "taxa", "species", "name", "scientific_name")
  taxon_column <- if (!is.null(with_header)) {
    match(TRUE, tolower(trimws(names(with_header))) %in% accepted_headers)
  } else {
    NA_integer_
  }

  values <- if (!is.na(taxon_column)) {
    with_header[[taxon_column]]
  } else {
    without_header <- read.table(
      path,
      header = FALSE,
      sep = separator,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM",
      quote = "\"",
      comment.char = ""
    )
    if (ncol(without_header) < 1L) stop("The CSV file does not contain a taxon column.")
    without_header[[1]]
  }

  values <- normalize_name(as.character(values))
  unique(values[!is.na(values) & nzchar(values)])
}

# Read a community table: either wide (one row per sample, first column the
# sample name, one column per taxon with abundances or 0/1) or long (columns
# `sample` and `taxon`, optionally `abundance`). Returns a samples x taxa
# numeric matrix.
read_community_csv <- function(path) {
  df <- read.table(path, header = TRUE, sep = detect_separator(path),
                   stringsAsFactors = FALSE, check.names = FALSE,
                   fileEncoding = "UTF-8-BOM", quote = "\"", comment.char = "")
  if (nrow(df) == 0L || ncol(df) < 2L) {
    stop("The table needs one row per sample and one column per taxon.")
  }
  headers <- tolower(trimws(names(df)))
  taxon_col <- match(TRUE, headers %in% c("taxon", "taxa", "species", "name", "scientific_name"))
  sample_col <- match(TRUE, headers %in% c("sample", "site", "station", "plot"))

  if (!is.na(taxon_col) && !is.na(sample_col)) {
    value_col <- match(TRUE, headers %in% c("abundance", "count", "presence", "n"))
    values <- if (is.na(value_col)) rep(1, nrow(df)) else suppressWarnings(as.numeric(df[[value_col]]))
    values[is.na(values)] <- 0
    taxa <- normalize_name(as.character(df[[taxon_col]]))
    samples <- trimws(as.character(df[[sample_col]]))
    keep <- !is.na(taxa) & nzchar(taxa) & !is.na(samples) & nzchar(samples)
    comm <- tapply(values[keep], list(samples[keep], taxa[keep]), sum)
    comm[is.na(comm)] <- 0
    comm <- matrix(as.numeric(comm), nrow = nrow(comm), dimnames = dimnames(comm))
  } else {
    first <- df[[1]]
    if (!is.numeric(first)) {
      samples <- trimws(as.character(first))
      df <- df[-1]
    } else {
      samples <- paste0("sample", seq_len(nrow(df)))
    }
    if (ncol(df) < 1L) stop("The table needs one row per sample and one column per taxon.")
    comm <- vapply(df, function(column) {
      value <- suppressWarnings(as.numeric(column))
      value[is.na(value)] <- 0
      value
    }, numeric(nrow(df)))
    if (is.null(dim(comm))) comm <- matrix(comm, nrow = 1L, dimnames = list(NULL, names(df)))
    rownames(comm) <- make.unique(ifelse(is.na(samples) | !nzchar(samples), "sample", samples))
    colnames(comm) <- normalize_name(names(df))
  }
  if (any(comm < 0)) stop("Abundances must be non-negative.")
  if (anyDuplicated(colnames(comm))) stop("Each taxon must appear in a single column.")
  comm <- comm[, colSums(comm) > 0, drop = FALSE]
  comm[rowSums(comm) > 0, , drop = FALSE]
}

# Read a pasted community table (CSV text) with read_community_csv().
read_community_text <- function(text) {
  if (nchar(text, type = "chars") > MAX_COMMUNITY_TEXT) {
    stop("The pasted table is too long for the web app.")
  }
  file <- tempfile(fileext = ".csv")
  on.exit(unlink(file))
  writeLines(enc2utf8(text), file, useBytes = TRUE)
  read_community_csv(file)
}

# Run a taxodist call and return list(value, warnings, error). Warnings and
# errors are collected so they can be shown to the user instead of being lost;
# cli messages are muted.
run_query <- function(expr) {
  warnings <- character(0)
  error <- NULL
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      error <<- conditionMessage(e)
      NULL
    }),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage")
  )
  list(value = value, warnings = unique(warnings), error = error)
}

# Strip ANSI colour codes and cli bullets from package messages.
clean_message <- function(x) {
  x <- gsub("\033\\[[0-9;]*m", "", x)
  trimws(gsub("[✖ℹ✔•!]\\s", "", x))
}

format_distance <- function(x, digits = 6) {
  vapply(as.numeric(x), function(value) {
    if (is.na(value)) "NA"
    else if (is.infinite(value)) "∞"
    else format(round(value, digits), scientific = FALSE)
  }, character(1))
}

common_prefix_depth <- function(a, b) {
  n <- min(length(a), length(b))
  if (n == 0L) return(0L)
  differs <- which(a[seq_len(n)] != b[seq_len(n)])
  as.integer(if (length(differs)) differs[[1L]] - 1L else n)
}

is_found <- function(status) status %in% c("resolved", "ambiguous")

STANDARD_RANKS <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")

rank_is_standard <- function(rank) {
  !is.na(rank) & tolower(sub("^.*\\s", "", rank)) %in% STANDARD_RANKS
}

# Scientific names are italicised from the genus down (ICZN, ICN): genus,
# subgenus, species and infraspecific names. Higher taxa and clades are set in
# roman. "Section" and "series" are left out: zoological classifications use
# them above the genus (Raptores, Otophysa). When the source gives no usable
# rank, only a binomial or trinomial is recognised as such.
ITALIC_RANKS <- c("genus", "subgenus", "infragenus", "species group", "species subgroup",
                  "species", "subspecies", "variety", "varietas", "subvariety",
                  "form", "forma", "subform", "infraspecific name")
name_is_italic <- function(name, rank = NA_character_) {
  name <- as.character(name)
  rank <- rep_len(tolower(trimws(as.character(rank))), length(name))
  informative <- !is.na(rank) & nzchar(rank) & !rank %in% c("no rank", "clade", "unranked")
  binomial <- grepl(paste0("^[A-Z][a-z]+(-[a-z]+)? (\\([A-Z][a-z]+\\) )?[a-z]+(-[a-z]+)?",
                           "( ((subsp|var|f)\\. )?[a-z]+(-[a-z]+)?)?$"), name)
  !is.na(name) & ifelse(informative, rank %in% ITALIC_RANKS, binomial)
}

# A name, in italics when name_is_italic() says so.
sci <- function(name, rank = NA_character_) {
  if (length(name) == 1L && !is.na(name) && isTRUE(name_is_italic(name, rank))) tags$em(class = "sci", name) else name
}

# Rank of the last node of resolved name i (NA when the source gives none).
terminal_rank <- function(res, i) {
  if (!"ranks" %in% names(res)) return(NA_character_)
  r <- res$ranks[[i]]
  if (length(r)) as.character(r[[length(r)]]) else NA_character_
}

# Named logical (by input and resolved name): which names to italicise.
italic_lookup <- function(res) {
  if (is.null(res) || !nrow(res)) return(logical(0))
  it <- vapply(seq_len(nrow(res)), function(i) {
    nm <- if ("resolved_name" %in% names(res) && !is.na(res$resolved_name[[i]])) res$resolved_name[[i]] else res$input[[i]]
    isTRUE(name_is_italic(nm, terminal_rank(res, i)))
  }, logical(1))
  out <- stats::setNames(it, res$input)
  if ("resolved_name" %in% names(res)) out <- c(out, stats::setNames(it, res$resolved_name)[!is.na(res$resolved_name)])
  out
}

# Restore the global random number generator state after `expr`.
with_seed <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  })
  set.seed(seed)
  expr
}

# Subset of a dist object, keeping the metric it records.
subset_dist <- function(d, labels) {
  full <- as.matrix(d)[labels, labels, drop = FALSE]
  out <- stats::as.dist(full)
  attr(out, "method") <- attr(d, "method", exact = TRUE)
  out
}

# Coordinates for drawing a phylo object from taxo_tree(): tips at distance 0,
# each internal node at the distance separating the taxa that diverge there.
tree_layout <- function(tree) {
  n_tips <- length(tree$tip.label)
  n_nodes <- n_tips + tree$Nnode
  height <- numeric(n_nodes)
  for (row in rev(seq_len(nrow(tree$edge)))) {
    parent <- tree$edge[row, 1]
    child <- tree$edge[row, 2]
    height[parent] <- max(height[parent], height[child] + tree$edge.length[row])
  }
  y <- numeric(n_nodes)
  y[seq_len(n_tips)] <- seq_len(n_tips)
  for (row in rev(seq_len(nrow(tree$edge)))) {
    parent <- tree$edge[row, 1]
    children <- tree$edge[tree$edge[, 1] == parent, 2]
    y[parent] <- mean(range(y[children]))
  }
  x <- 2 * height
  edges <- data.frame(
    x = x[tree$edge[, 2]], xend = x[tree$edge[, 1]],
    y = y[tree$edge[, 2]], yend = y[tree$edge[, 2]]
  )
  internal <- (n_tips + 1L):n_nodes
  verticals <- do.call(rbind, lapply(internal, function(node) {
    children <- tree$edge[tree$edge[, 1] == node, 2]
    data.frame(x = x[node], xend = x[node], y = min(y[children]), yend = max(y[children]))
  }))
  list(
    segments = rbind(edges, verticals),
    tips = data.frame(x = 0, y = y[seq_len(n_tips)], label = tree$tip.label),
    nodes = data.frame(x = x[internal], y = y[internal], label = tree$node.label),
    max_x = max(x)
  )
}

# ── Theme / UI ────────────────────────────────────────────────────────────────

# Palette, fonts and components follow the documentation website
# (https://taxodist.github.io, styles.css): Lato, warm paper colours in light
# mode, dark brown surfaces in dark mode, and a solid brown navbar.
app_theme <- bs_theme(
  version = 5,
  bg            = "#faf6ee",
  fg            = "#342416",
  primary       = "#69431f",
  secondary     = "#8b5e3c",
  success       = "#6b7c3a",
  info          = "#6d5948",
  font_scale    = 0.95,
  base_font     = font_google("Lato", wght = c(400, 700)),
  heading_font  = font_google("Lato", wght = c(400, 700)),
  code_font     = font_google("DM Mono", wght = c(400, 500))
) |>
  bs_add_rules("
    :root, html[data-bs-theme='light'] {
      --bg:       #faf6ee;
      --ink:      #342416;
      --muted:    #6d5948;
      --accent:   #69431f;
      --accent-2: #8b5e3c;
      --ok:       #6b7c3a;
      --rule:     #d9c9b0;
      --surface:  #f3ede0;
      --code-bg:  #ede5d0;
      --nav-bg:     #5c3d1e;
      --nav-border: #8b5e3c;
      /* Older names used throughout the app */
      --border:  #69431f;
      --branch:  #8b5e3c;
      --tip:     #b8865a;
      --card-bg: #f3ede0;
      --lineage-bg:          #fbf8f2;
      --lineage-text:        #342416;
      --lineage-shared-bg:   #e5d5bc;
      --lineage-shared-text: #40270f;
      --lineage-mrca-bg:     #69431f;
      --lineage-mrca-text:   #fffaf3;
      --lineage-desc-bg:     #f0e4d0;
      --lineage-desc-text:   #5b3b20;
      --success-bg:          #e3eddc;
      --success-text:        #28451f;
      --danger-bg:           #f5d8d1;
      --danger-text:         #6b1a0a;
      --notice-bg:           #f7f0e5;
      --notice-text:         #5a462f;
      --overlay-bg:          rgba(250,246,238,0.72);
      --primary-text:        #fffaf3;
      --primary-hover-bg:    #8b5e3c;
      --primary-hover-text:  #fffaf3;
      --shadow:              0 1px 3px rgba(52,36,22,0.08);
      --bs-body-bg:       var(--bg);
      --bs-body-color:    var(--ink);
      --bs-emphasis-color: var(--ink);
      --bs-secondary-color: var(--muted);
      --bs-tertiary-bg:   var(--surface);
      --bs-card-bg:       var(--card-bg);
      --bs-border-color:  var(--rule);
      --bs-primary:       var(--accent);
      --bs-link-color:    var(--accent);
      --bs-link-color-rgb: 105,67,31;
      --bs-link-hover-color: var(--accent-2);
      --bs-link-hover-color-rgb: 139,94,60;
    }

    html[data-bs-theme='dark'] {
      --bg:       #1a1a1a;
      --ink:      #f2eee7;
      --muted:    #b9ac9d;
      --accent:   #e5c19d;
      --accent-2: #c2946d;
      --ok:       #a3b86e;
      --rule:     #453d35;
      --surface:  #26211c;
      --code-bg:  #2d2620;
      --nav-bg:     #2a231d;
      --nav-border: #453d35;
      --border:  #e5c19d;
      --branch:  #c2946d;
      --tip:     #ede5d0;
      --card-bg: #26211c;
      --lineage-bg:          #211d18;
      --lineage-text:        #f2eee7;
      --lineage-shared-bg:   #493726;
      --lineage-shared-text: #f6eadc;
      --lineage-mrca-bg:     #d8b38c;
      --lineage-mrca-text:   #24160a;
      --lineage-desc-bg:     #382b20;
      --lineage-desc-text:   #eed7be;
      --success-bg:          #2d412b;
      --success-text:        #dcebd8;
      --danger-bg:           #4b2925;
      --danger-text:         #f5d4cc;
      --notice-bg:           #33291f;
      --notice-text:         #e3d3bf;
      --overlay-bg:          rgba(20,18,16,0.78);
      --primary-text:        #24160a;
      --primary-hover-bg:    #c2946d;
      --primary-hover-text:  #1a120b;
      --shadow:              0 1px 3px rgba(0,0,0,0.35);
      --bs-body-bg:       var(--bg);
      --bs-body-color:    var(--ink);
      --bs-emphasis-color: var(--ink);
      --bs-secondary-color: var(--muted);
      --bs-tertiary-bg:   var(--surface);
      --bs-card-bg:       var(--card-bg);
      --bs-border-color:  var(--rule);
      --bs-primary:       var(--accent);
      --bs-link-color:    var(--accent);
      --bs-link-color-rgb: 229,193,157;
      --bs-link-hover-color: var(--accent-2);
      --bs-link-hover-color-rgb: 194,148,109;
    }

    body {
      background-color: var(--bg);
      color: var(--ink);
      line-height: 1.55;
      overflow-x: hidden;
    }
    h1, h2, h3, h4, h5, h6 {
      color: var(--ink);
      font-weight: 600;
      letter-spacing: -0.012em;
    }
    a { color: var(--accent); text-underline-offset: 0.16em; }
    a:hover { color: var(--accent-2); }
    code, .mono { font-family: 'DM Mono', SFMono-Regular, Menlo, monospace; }

    /* ── Navbar (same bar as the website) ── */
    .navbar {
      background-color: var(--nav-bg) !important;
      border-bottom: 1px solid var(--nav-border);
      box-shadow: 0 5px 18px rgba(27,18,10,0.12);
      padding-top: 0.3rem;
      padding-bottom: 0.3rem;
    }
    .navbar .navbar-brand {
      display: inline-flex;
      align-items: center;
      gap: 0.55rem;
      color: #faf6ee !important;
      font-weight: 700;
      font-size: 1.25rem;
      letter-spacing: -0.02em;
      padding: 0;
      margin-right: 1.5rem;
    }
    .brand-logo { height: 34px; width: auto; display: block; }
    .brand-logo.logo-dark { display: none; }
    html[data-bs-theme='dark'] .brand-logo.logo-light { display: none; }
    html[data-bs-theme='dark'] .brand-logo.logo-dark { display: block; }
    /* Link colours and the active underline match the website's navbar. */
    .navbar .nav-link {
      color: #faf6ee !important;
      font-size: 0.95rem;
      padding-left: 0.8rem !important;
      padding-right: 0.8rem !important;
    }
    .navbar .nav-link:hover,
    .navbar .nav-link:focus { color: #e5d6c5 !important; }
    .navbar .nav-link.active,
    .navbar .nav-item.show > .nav-link {
      color: #ffffff !important;
      box-shadow: inset 0 -2px 0 #e5c19d;
    }
    .navbar .navbar-toggler { border-color: rgba(250,246,238,0.35); }
    .navbar .dropdown-menu {
      background: var(--bg);
      border: 1px solid var(--rule);
      border-radius: 0.5rem;
      box-shadow: 0 10px 28px rgba(27,18,10,0.18);
      padding: 0.35rem;
      min-width: 13rem;
    }
    .navbar .dropdown-item {
      color: var(--ink);
      border-radius: 0.35rem;
      padding: 0.45rem 0.8rem;
      font-size: 0.93rem;
    }
    .navbar .dropdown-item:hover,
    .navbar .dropdown-item:focus { background: var(--surface); color: var(--accent); }
    .navbar .dropdown-item.active,
    .navbar .dropdown-item:active {
      background: var(--surface);
      color: var(--accent);
      font-weight: 600;
      box-shadow: inset 3px 0 0 var(--accent-2);
    }
    .navbar-tools {
      display: flex;
      align-items: center;
      gap: 0.5rem;
    }
    .navbar-tools .fa,
    .navbar-tools svg.svg-inline--fa,
    .navbar-tools > svg { color: rgba(250,246,238,0.75); }
    .navbar-tools .shiny-input-container,
    .navbar-tools .form-group { margin: 0 !important; width: auto !important; }
    .navbar-tools select.lang-select {
      width: auto;
      min-width: 0;
      height: 32px;
      padding: 0.15rem 1.9rem 0.15rem 0.6rem;
      font-size: 0.85rem;
      color: #faf6ee;
      background-color: rgba(250,246,238,0.08);
      background-image: url(\"data:image/svg+xml,%3csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 16 16'%3e%3cpath fill='none' stroke='%23faf6ee' stroke-linecap='round' stroke-linejoin='round' stroke-width='2' d='m2 5 6 6 6-6'/%3e%3c/svg%3e\");
      border: 1px solid rgba(250,246,238,0.3);
      border-radius: 0.35rem;
    }
    .navbar-tools select.lang-select option { color: #342416; background: #faf6ee; }
    .navbar-tools bslib-input-dark-mode {
      --text-1: #faf6ee;
      --text-2: #e5d6c5;
      display: inline-flex;
    }
    .navbar-tools .container-fluid { padding: 0; }

    /* ── Page heading of each tool ── */
    .tab-page { padding-top: 1.1rem; padding-bottom: 1.5rem; }
    .tab-heading {
      display: flex;
      flex-wrap: wrap;
      align-items: baseline;
      gap: 0.15rem 0.5rem;
      margin: 0 0 1rem;
      padding-bottom: 0.45rem;
      border-bottom: 1px solid var(--rule);
    }
    .tab-heading .tab-group {
      font-size: 0.95rem;
      color: var(--muted);
    }
    .tab-heading .tab-sep { color: var(--rule); }
    .tab-heading h2 { font-size: 1.35rem; margin: 0; }

    /* ── Global settings bar ── */
    .settings-bar {
      display: flex;
      flex-wrap: wrap;
      align-items: flex-end;
      gap: 0.4rem 1.2rem;
      padding: 0.8rem 1.5rem 0.2rem;
      margin: 0 calc(-1 * var(--bs-gutter-x, 1.5rem) * 0.5);
      background: var(--surface);
      border-bottom: 1px solid var(--rule);
    }
    .settings-bar .settings-item { min-width: 0; }
    .settings-bar .metric-item { flex: 0 1 270px; }
    .settings-bar .within-item { flex: 0 1 230px; }
    .settings-bar .source-item { flex: 0 1 220px; }
    .settings-bar .citation-item {
      flex: 1 1 100%;
      padding-bottom: 0.6rem;
      font-size: 0.76rem;
      color: var(--muted);
      overflow-wrap: anywhere;
    }
    .settings-bar .citation-item a { color: var(--muted); }
    .settings-bar .fallback-item { flex: 1 1 100%; }
    .settings-bar .fallback-item:empty { display: none; }
    .source-note { font-size: 0.78rem; color: var(--muted); margin-bottom: 0.5rem; }
    .settings-bar .formula-item { flex: 1 1 320px; padding-bottom: 1rem; }
    .settings-bar .status-item { flex: 0 0 auto; padding-bottom: 1rem; }
    .settings-bar .selectize-input,
    .settings-bar .form-control,
    .settings-bar .form-select {
      background-color: var(--bg) !important;
      color: var(--ink) !important;
      border-color: var(--rule) !important;
    }
    .selectize-dropdown {
      background: var(--bg) !important;
      color: var(--ink) !important;
      border-color: var(--rule) !important;
    }
    .selectize-dropdown .option { background: transparent; color: var(--ink) !important; }
    .selectize-dropdown .option.active,
    .selectize-dropdown .option.selected {
      background: var(--lineage-shared-bg) !important;
      color: var(--lineage-shared-text) !important;
    }
    .selectize-input {
      background-color: var(--bg) !important;
      color: var(--ink) !important;
      border-color: var(--rule) !important;
      box-shadow: none !important;
    }
    .selectize-input > input { color: var(--ink) !important; }
    .metric-formula {
      font-family: 'DM Mono', monospace;
      font-size: 0.76rem;
      line-height: 1.45;
      color: var(--ink);
      background: var(--code-bg);
      border-left: 3px solid var(--branch);
      border-radius: 0.2rem;
      padding: 0.4rem 0.7rem;
    }
    .metric-formula:empty { display: none; }
    .server-status {
      display: inline-flex;
      align-items: center;
      gap: 0.4rem;
      font-size: 0.8rem;
      color: var(--muted);
      white-space: nowrap;
    }
    .server-status .status-dot {
      width: 7px;
      height: 7px;
      border-radius: 50%;
      background: var(--muted);
      flex: 0 0 7px;
    }
    .server-status.online .status-dot { background: var(--ok); }
    .server-status.offline { color: var(--danger-text); }
    .server-status.offline .status-dot { background: var(--danger-text); }

    /* Notice with one-click alternatives when the selected source is down */
    .source-fallback {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 0.5rem 1rem;
      margin: 0.1rem 0 0.7rem;
      padding: 0.65rem 0.9rem;
      border: 1px solid var(--rule);
      border-left: 3px solid var(--danger-text);
      border-radius: 0.35rem;
      background: var(--bg);
      color: var(--ink);
      font-size: 0.86rem;
    }
    .source-fallback .fallback-text { flex: 1 1 320px; min-width: 0; }
    .source-fallback .fallback-text .fa,
    .source-fallback .fallback-text svg { color: var(--danger-text); margin-right: 0.35rem; }
    .source-fallback .fallback-actions { display: flex; flex-wrap: wrap; gap: 0.5rem; }

    /* ── Tabsets inside results (same as the website tabsets) ── */
    .nav-tabs { border-bottom: 1px solid var(--rule); }
    .nav-tabs .nav-link {
      color: var(--muted);
      border: none;
      border-bottom: 2px solid transparent;
      border-radius: 0;
    }
    .nav-tabs .nav-link:hover { color: var(--accent); }
    .nav-tabs .nav-link.active {
      color: var(--accent);
      border-bottom-color: var(--accent);
      background: transparent;
    }

    /* ── Cards ── */
    .card {
      --bs-card-bg: var(--surface);
      --bs-card-color: var(--ink);
      border: 1px solid var(--rule);
      border-radius: 0.5rem;
      background: var(--surface);
      color: var(--ink);
    }
    .tab-page .card .shiny-input-container:not(.shiny-input-container-inline) { width: 100%; }
    /* Run + example buttons share a row while they fit, else wrap. */
    .tab-page .d-flex.gap-2 { flex-wrap: wrap; }
    .tab-page .d-flex.gap-2 > .btn { flex: 1 1 auto; white-space: nowrap; }
    /* Input cards hold a padded div inside the padded card body. */
    .card > .card-body > .p-3:first-child { padding: 0.25rem !important; }
    .card-header {
      background: transparent;
      border-bottom: 1px solid var(--rule);
      font-size: 1rem;
      font-weight: 600;
      color: var(--ink);
      padding: 0.7rem 1.1rem;
    }

    /* ── Inputs ── */
    .form-control, .form-select {
      background-color: var(--bg);
      border: 1px solid var(--rule);
      border-radius: 0.35rem;
      font-size: 0.92rem;
      color: var(--ink);
    }
    .form-control::placeholder { color: var(--muted); opacity: 0.75; }
    .form-control:focus, .form-select:focus {
      background-color: var(--bg);
      color: var(--ink);
      border-color: var(--accent-2);
      box-shadow: 0 0 0 3px rgba(139,94,60,0.2);
    }
    .form-label, .control-label {
      font-size: 0.86rem;
      font-weight: 600;
      color: var(--ink);
      margin-bottom: 0.3rem;
    }
    .form-check-input:checked { background-color: var(--accent); border-color: var(--accent); }
    .input-group .btn-file,
    .input-group .btn-default {
      background: var(--surface);
      border: 1px solid var(--rule);
      color: var(--ink);
    }
    .progress { background-color: var(--rule); }
    .progress-bar { background-color: var(--accent-2); }

    /* ── Buttons (as on the website) ── */
    .btn {
      border-radius: 0.5rem;
      font-weight: 600;
    }
    .btn-primary {
      --bs-btn-bg: var(--accent);
      --bs-btn-border-color: var(--accent);
      --bs-btn-color: var(--primary-text);
      --bs-btn-hover-bg: var(--accent-2);
      --bs-btn-hover-border-color: var(--accent-2);
      --bs-btn-hover-color: var(--primary-hover-text);
      --bs-btn-active-bg: var(--accent-2);
      --bs-btn-active-border-color: var(--accent-2);
      --bs-btn-active-color: var(--primary-hover-text);
      background: var(--accent);
      border-color: var(--accent);
      color: var(--primary-text);
    }
    .btn-primary:hover,
    .btn-primary:focus {
      background: var(--primary-hover-bg);
      border-color: var(--primary-hover-bg);
      color: var(--primary-hover-text);
    }
    .btn-outline-secondary,
    .btn-default:not(.btn-primary) {
      border-color: var(--rule);
      color: var(--muted);
      background: transparent;
      font-size: 0.85rem;
    }
    .btn-outline-secondary:hover,
    .btn-outline-secondary:focus,
    .btn-default:not(.btn-primary):hover {
      background: var(--surface);
      border-color: var(--accent-2);
      color: var(--accent);
    }
    .modal-content {
      background: var(--bg);
      color: var(--ink);
      border: 1px solid var(--rule);
    }

    /* ── Tables (DT and plain) ── */
    .table {
      --bs-table-bg: transparent;
      --bs-table-color: var(--ink);
      --bs-table-border-color: var(--rule);
      --bs-table-striped-bg: rgba(139,94,60,0.05);
      --bs-table-striped-color: var(--ink);
      --bs-table-hover-bg: rgba(139,94,60,0.1);
      --bs-table-hover-color: var(--ink);
      color: var(--ink);
      border-color: var(--rule);
    }
    .table > thead > tr > th,
    table.dataTable > thead > tr > th {
      background: var(--surface);
      color: var(--ink);
      font-weight: 600;
      border-bottom: 1px solid var(--rule) !important;
    }
    table.dataTable td, table.dataTable th { border-color: var(--rule) !important; }
    .dataTables_wrapper {
      font-size: 0.85rem;
      max-width: 100%;
      overflow-x: auto;
      color: var(--ink);
    }
    .dataTables_wrapper .dataTables_info { color: var(--muted); }
    .dataTables_wrapper .page-link,
    .dataTables_wrapper .paginate_button {
      color: var(--accent) !important;
      background: var(--bg);
      border-color: var(--rule);
    }
    .dataTables_wrapper .page-item.active .page-link,
    .dataTables_wrapper .paginate_button.current {
      background: var(--accent) !important;
      border-color: var(--accent) !important;
      color: var(--primary-text) !important;
    }
    .dataTables_wrapper .page-item.disabled .page-link { color: var(--muted) !important; background: var(--bg); }
    .dataTables_wrapper .form-control,
    .dataTables_wrapper .form-select { background-color: var(--bg); color: var(--ink); border-color: var(--rule); }

    /* ── Empty state of a results column ── */
    .empty-state {
      padding: 0.2rem 0;
      color: var(--muted);
      max-width: 70ch;
    }

    /* ── Result box ── */
    .result-box {
      background: var(--bg);
      border: 1px solid var(--rule);
      border-radius: 0.5rem;
      padding: 1.1rem 1.3rem;
    }
    .result-distance {
      font-size: 2.2rem;
      color: var(--border);
      font-weight: 600;
      line-height: 1;
    }
    .result-label {
      font-size: 0.86rem;
      color: var(--muted);
    }
    .sci { font-style: italic; }
    .result-mrca {
      color: var(--branch);
      font-size: 1.05rem;
    }
    .result-meta {
      font-size: 0.82rem;
      color: var(--muted);
    }
    .metric-chip {
      display: inline-block;
      font-family: 'DM Mono', monospace;
      font-size: 0.68rem;
      text-transform: none;
      letter-spacing: 0;
      border: 1px solid var(--rule);
      border-radius: 2px;
      padding: 0 0.35rem;
      margin-left: 0.35rem;
      color: var(--branch);
    }

    /* ── Lineage display ── */
    .lineage-node {
      display: inline-block;
      background: var(--lineage-bg);
      border: 1px solid var(--rule);
      border-radius: 2px;
      padding: 0.1rem 0.5rem;
      margin: 0.15rem 0.1rem;
      font-size: 0.8rem;
      color: var(--lineage-text);
    }
    .lineage-node.shared {
      background: var(--lineage-shared-bg);
      border-color: var(--branch);
      color: var(--lineage-shared-text);
      font-weight: 600;
    }
    .lineage-node.mrca {
      background: var(--lineage-mrca-bg);
      color: var(--lineage-mrca-text);
      border-color: var(--lineage-mrca-bg);
      font-weight: 700;
    }
    .lineage-arrow {
      color: var(--rule);
      font-size: 0.75rem;
      margin: 0 0.05rem;
    }
    .rank-badge {
      display: inline-block;
      font-family: 'DM Mono', monospace;
      font-style: normal;
      font-weight: 400;
      font-size: 0.66rem;
      color: var(--muted);
      border: 1px solid var(--rule);
      border-radius: 2px;
      padding: 0 0.25rem;
      margin-right: 0.3rem;
      vertical-align: 1px;
      background: var(--bg);
    }
    .rank-badge.rank-standard {
      color: var(--border);
      border-color: var(--branch);
      font-weight: 600;
    }
    .lineage-node.mrca .rank-badge {
      color: var(--lineage-mrca-text);
      border-color: currentColor;
      background: transparent;
    }

    /* ── Coverage pills ── */
    .cov-found    { background: var(--success-bg); color: var(--success-text); }
    .cov-notfound { background: var(--danger-bg); color: var(--danger-text); }
    .cov-ambiguous { outline: 1px dashed var(--success-text); outline-offset: -3px; }
    .cov-pill {
      display: inline-block;
      border-radius: 2px;
      padding: 0.2rem 0.6rem;
      font-size: 0.8rem;
      font-family: 'DM Mono', monospace;
      margin: 0.2rem;
    }
    .lineage-node.descending {
      background: var(--lineage-desc-bg);
      border-color: var(--tip);
      color: var(--lineage-desc-text);
    }

    .membership-result {
      border: 1px solid var(--rule);
      border-radius: 0.35rem;
      padding: 0.6rem 1rem;
      margin-top: 0.8rem;
      font-size: 0.88rem;
    }
    .membership-result.member {
      background: var(--success-bg);
      color: var(--success-text);
    }
    .membership-result.non-member {
      background: var(--danger-bg);
      color: var(--danger-text);
    }

    .warning-icon { color: var(--branch); font-style: normal; }
    .depth-value { color: var(--muted); }
    .table > tbody > tr.shallow-lineage-row > * {
      background-color: var(--notice-bg);
    }
    .data-quality-notice {
      background: var(--notice-bg);
      border: 1px solid var(--rule);
      border-left: 3px solid var(--branch);
      border-radius: 0.35rem;
      padding: 0.7rem 1rem;
      margin-bottom: 0.8rem;
      font-size: 0.83rem;
      color: var(--notice-text);
    }
    .data-quality-notice.notice-error,
    .data-quality-notice.notice-offline {
      background: var(--danger-bg);
      color: var(--danger-text);
      border-left-color: var(--danger-text);
    }
    .data-quality-notice .fa,
    .data-quality-notice svg { margin-right: 0.35rem; }
    .coverage-found-count { color: var(--success-text); }
    .coverage-missing-count { color: var(--danger-text); }

    /* ── Resolution audit ── */
    details.audit {
      border: 1px solid var(--rule);
      border-radius: 0.5rem;
      background: var(--card-bg);
      margin-bottom: 1rem;
    }
    details.audit > summary {
      cursor: pointer;
      font-size: 0.95rem;
      font-weight: 600;
      color: var(--border);
      padding: 0.7rem 1.1rem;
    }
    details.audit > summary .audit-counts {
      font-weight: 400;
      font-size: 0.8rem;
      color: var(--muted);
      margin-left: 0.4rem;
    }
    .audit-table { font-size: 0.82rem; margin-bottom: 0; }
    .audit-table th, .audit-table td { padding: 0.35rem 0.6rem; vertical-align: middle; }
        .audit-table td.mono { font-family: 'DM Mono', monospace; font-size: 0.76rem; }
    select.candidate-pick {
      max-width: 340px;
      font-size: 0.76rem;
      padding-top: 0.15rem;
      padding-bottom: 0.15rem;
    }
    .status-pill {
      display: inline-block;
      border-radius: 2px;
      padding: 0.05rem 0.45rem;
      font-family: 'DM Mono', monospace;
      font-size: 0.7rem;
      white-space: nowrap;
    }
    .status-resolved { background: var(--success-bg); color: var(--success-text); }
    .status-ambiguous { background: var(--notice-bg); color: var(--notice-text); border: 1px solid var(--branch); }
    .status-unresolved { background: var(--danger-bg); color: var(--danger-text); }
    .status-retrieval_error { background: var(--notice-bg); color: var(--danger-text); border: 1px dashed var(--danger-text); }
    .status-chosen { margin-left: 0.3rem; font-size: 0.68rem; color: var(--branch); font-style: italic; }

    /* ── Interactive nodes, links, and notices ── */
    .lineage-node[data-node] { cursor: pointer; }
    .lineage-node[data-node]:hover,
    .lineage-node[data-node]:focus-visible {
      outline: 2px solid var(--tip);
      outline-offset: 1px;
    }
    .example-link {
      color: var(--branch);
      cursor: pointer;
      font-style: italic;
      text-decoration: underline dotted;
      white-space: nowrap;
    }
    .example-link:hover { color: var(--border); }
    .cov-unknown { background: var(--notice-bg); color: var(--notice-text); border: 1px dashed var(--branch); }
    .coverage-unknown-count { color: var(--notice-text); }
    .search-id { font-weight: 700; color: var(--border); }
    .result-actions {
      display: flex;
      flex-wrap: wrap;
      gap: 0.5rem;
      margin-top: 0.8rem;
    }
    .result-actions .btn { font-size: 0.8rem; }
    .bundle-meta {
      display: grid;
      grid-template-columns: max-content 1fr;
      gap: 0.25rem 1rem;
      font-size: 0.84rem;
      margin: 0.6rem 0 0;
    }
    .bundle-meta dt {
      font-weight: 400;
      font-size: 0.84rem;
      color: var(--muted);
      align-self: center;
    }
    .bundle-meta dd { margin: 0; }

    /* ── Wikipedia pictures of the compared taxa ── */
    .taxon-images { display: flex; flex-wrap: wrap; gap: 1rem; margin: 0 0 1rem; }
    .taxon-images:not(:has(figure[data-state='ok'])) { display: none; }
    figure.taxon-image { margin: 0; width: 180px; display: none; }
    figure.taxon-image[data-state='ok'] { display: block; }
    figure.taxon-image img {
      width: 100%;
      height: 130px;
      object-fit: cover;
      border: 1px solid var(--rule);
      border-radius: 0.35rem;
      display: block;
    }
    figure.taxon-image figcaption {
      font-size: 0.8rem;
      color: var(--muted);
      margin-top: 0.25rem;
    }
    figure.taxon-image .taxon-image-name { color: var(--ink); }
    figure.taxon-image figcaption a { color: var(--muted); }

    /* ── Misc ── */
    .section-divider {
      border: none;
      border-top: 1px solid var(--rule);
      margin: 1.2rem 0;
    }
    .taxon-tag {
      display: inline-block;
      background: var(--bg);
      border: 1px solid var(--rule);
      border-radius: 2px;
      padding: 0.1rem 0.45rem;
      font-size: 0.78rem;
      margin: 0.1rem;
    }
    .distance-track {
      position: relative;
      height: 8px;
      width: 100%;
      border-radius: 999px;
      background: var(--rule);
    }
    .distance-marker {
      position: absolute;
      top: 50%;
      width: 12px;
      height: 12px;
      border-radius: 50%;
      transform: translate(-50%, -50%);
      border: 2px solid var(--card-bg);
      background: var(--branch);
    }
    .distance-marker.closest { background: var(--border); }
    .distance-marker.candidate { background: var(--branch); }

    /* ── Footer (links as on the website) ── */
    .app-footer.container-fluid {
      width: auto;
      margin: 2rem 0.75rem 0;
      padding: 1rem 0 1.4rem;
      border-top: 1px solid var(--rule);
      color: var(--muted);
      font-size: 0.85rem;
    }
    .app-footer .footer-row {
      display: flex;
      flex-wrap: wrap;
      justify-content: space-between;
      align-items: center;
      gap: 0.5rem 1.5rem;
    }
    .app-footer .footer-links {
      display: flex;
      flex-wrap: wrap;
      gap: 0.35rem 1.1rem;
      list-style: none;
      margin: 0;
      padding: 0;
    }
    .app-footer a { color: var(--muted); text-decoration: none; }
    .app-footer a:hover { color: var(--accent); text-decoration: underline; }
    .app-footer .footer-sep { color: var(--rule); }
    .spinner-border { color: var(--border) !important; }

    /* ── Loading overlay ── */
    #loading_overlay {
      display: none;
      position: fixed;
      inset: 0;
      background: var(--overlay-bg);
      z-index: 9999;
      align-items: center;
      justify-content: center;
      flex-direction: column;
      gap: 0.8rem;
    }
    #loading_overlay.show { display: flex; }
    .loading-text {
      color: var(--border);
      font-size: 1rem;
    }
    :where(button, input, select, textarea, a, summary):focus-visible {
      outline: 3px solid var(--accent-2);
      outline-offset: 2px;
    }
    textarea { resize: vertical; }
    .shiny-html-output, .shiny-plot-output, .card, .col, [class*='col-'] { min-width: 0; }
    img, svg, canvas { max-width: 100%; }

    /* ── Collapsed navbar (tablets and phones) ── */
    @media (max-width: 991.98px) {
      .navbar .navbar-collapse {
        max-height: calc(100vh - 64px);
        overflow-y: auto;
        padding: 0.4rem 0 0.6rem;
      }
      .navbar .dropdown-menu {
        border: none;
        box-shadow: none;
        background: rgba(250,246,238,0.06);
        margin: 0.1rem 0 0.4rem 0.6rem;
      }
      .navbar .dropdown-item { color: rgba(250,246,238,0.9); }
      .navbar .dropdown-item:hover,
      .navbar .dropdown-item:focus,
      .navbar .dropdown-item.active {
        background: rgba(250,246,238,0.12);
        color: #ffffff;
        box-shadow: inset 3px 0 0 #e5c19d;
      }
      .navbar .nav-link.active,
      .navbar .nav-item.show > .nav-link { box-shadow: inset 3px 0 0 #e5c19d; }
      .navbar-tools {
        padding: 0.6rem 0.8rem 0;
        margin-top: 0.4rem;
        border-top: 1px solid rgba(250,246,238,0.18);
      }
    }

    /* ── Phones ── */
    @media (max-width: 767.98px) {
      .settings-bar { padding: 0.7rem 1rem 0.1rem; gap: 0.1rem 1rem; }
      .settings-bar .metric-item,
      .settings-bar .source-item,
      .settings-bar .within-item,
      .settings-bar .formula-item { flex: 1 1 100%; }
      .settings-bar .formula-item { padding-bottom: 0.6rem; }
      .settings-bar .status-item { padding-bottom: 0.6rem; }
      .tab-page { padding-top: 0.8rem; }
      .tab-heading h2 { font-size: 1.2rem; }
      .tab-page .row > [class*='col-'] + [class*='col-'] { margin-top: 1rem; }
      .bundle-meta { grid-template-columns: 1fr; }
    }
    @media (max-width: 575.98px) {
      /* Phones skip the formula box to save space (the metric label names it). */
      .settings-bar .formula-item { display: none; }
      .navbar .navbar-brand { font-size: 1.15rem; margin-right: 0.5rem; }
      .brand-logo { height: 32px; }
      .tab-page .d-flex.gap-2 { flex-direction: column; }
      .tab-page .d-flex.gap-2 > .btn { width: 100%; }
      .btn-primary { width: 100%; }
      .result-actions .btn,
      .modal .btn-primary { width: auto; }
      .result-distance { font-size: 2rem; }
      .source-fallback .fallback-actions { width: 100%; }
      .source-fallback .fallback-actions .btn { flex: 1 1 auto; width: auto; }
      .app-footer .footer-row { flex-direction: column; align-items: flex-start; }
    }
  ")


# ── UI ────────────────────────────────────────────────────────────────────────

taxa_upload_input <- function(id, label = "Or upload CSV (one taxon per row)") {
  fileInput(id, i18n$t(label),
            accept = ".csv", width = "100%",
            buttonLabel = gsub("<.*?>", "", i18n$t("Browse...")),
            placeholder = gsub("<.*?>", "", i18n$t("No file selected")))
}

# Page of one tool: a small heading (menu › tool) above its content, so the
# current tool is clear when it sits inside a navbar menu.
tab_page <- function(group, title, ...) {
  div(class = "container-fluid tab-page",
      div(class = "tab-heading",
          if (!is.null(group)) tagList(
            span(class = "tab-group", i18n$t(group)),
            span(class = "tab-sep", `aria-hidden` = "true", "›")
          ),
          h2(i18n$t(title))),
      ...)
}

APP_VERSION <- as.character(packageVersion("taxodist"))

# Theme before the first paint: ?theme=dark|light, else the choice saved in
# this browser, else the system preference. Storage may be unavailable
# (private windows, blocked cookies), hence the try/catch.
theme_boot_js <- "
(function() {
  var mode = null;
  try {
    var q = new URLSearchParams(window.location.search).get('theme');
    if (q === 'dark' || q === 'light') mode = q;
  } catch (e) {}
  if (!mode) {
    try {
      var saved = window.localStorage.getItem('taxodist-theme');
      if (saved === 'dark' || saved === 'light') mode = saved;
    } catch (e) {}
  }
  if (!mode) {
    mode = (window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches) ? 'dark' : 'light';
  }
  window.taxodistTheme = mode;
  document.documentElement.setAttribute('data-bs-theme', mode);
})();
"

# Runs right after the toggle is parsed, before its web component starts, so
# the toggle starts in the mode chosen above. A click on the toggle saves the
# new mode in this browser.
theme_toggle_js <- "
(function() {
  document.querySelectorAll('bslib-input-dark-mode').forEach(function(el) {
    el.setAttribute('mode', window.taxodistTheme || 'light');
  });
  document.addEventListener('click', function(event) {
    if (!event.target.closest || !event.target.closest('bslib-input-dark-mode')) return;
    setTimeout(function() {
      try {
        window.localStorage.setItem('taxodist-theme',
          document.documentElement.getAttribute('data-bs-theme') === 'dark' ? 'dark' : 'light');
      } catch (e) {}
    }, 50);
  }, true);
})();
"

app_head <- tags$head(
  tags$script(HTML(theme_boot_js)),
  tags$meta(
    name = "description",
    content = paste(
      "Compute taxonomic distances, distinctness, and community analyses",
      "in the browser from thirteen taxonomic sources, with the taxodist",
      "R package."
    )
  ),
  tags$meta(
    name = "google-site-verification",
    content = "_sq1opIeTo7uYCMfevdGTqez7DmT-iVVFboDbPylWx8"
  ),
  tags$meta(name = "theme-color", content = "#5c3d1e"),
  tags$link(rel = "icon", type = "image/png", sizes = "192x192", href = "favicon-192.png"),
  tags$link(rel = "apple-touch-icon", href = "favicon-192.png"),
  tags$link(rel = "preconnect", href = "https://fonts.googleapis.com")
)

# Translations, head tags, loading overlay and client-side handlers.
app_top <- tagList(
  shiny.i18n::usei18n(i18n),
  app_head,

  # Loading overlay
  div(id = "loading_overlay", role = "status", `aria-live` = "polite",
      div(class = "spinner-border", `aria-hidden` = "true"),
      div(class = "loading-text", i18n$t("Querying the taxonomic source…"))
  ),
  tags$script(HTML("
    Shiny.addCustomMessageHandler('show_loading', function(msg) {
      document.getElementById('loading_overlay').classList.add('show');
    });
    Shiny.addCustomMessageHandler('hide_loading', function(msg) {
      document.getElementById('loading_overlay').classList.remove('show');
    });

    Shiny.addCustomMessageHandler('translate_file_inputs', function(msg) {
      $('.shiny-input-container input[type=\"file\"]').each(function() {
        var $container = $(this).closest('.input-group');
        var $btn = $container.find('.btn-file');
        if($btn.length > 0 && $btn[0].childNodes.length > 0) {
           $btn[0].childNodes[0].nodeValue = msg.browse + ' ';
        }
        $container.find('input[type=\"text\"][readonly]').attr('placeholder', msg.no_file);
      });
    });

    Shiny.addCustomMessageHandler('set_document_lang', function(msg) {
      document.documentElement.setAttribute('lang', msg.lang);
    });

    /* Clicking (or pressing Enter/Space on) a lineage node explores that
       clade. The node carries its parent, which disambiguates homonyms, and
       the Taxonomicon ID when it is known. */
    function exploreNode(el) {
      Shiny.setInputValue('explore_node', {
        name: el.attr('data-node'),
        parent: el.attr('data-parent') || '',
        id: el.attr('data-id') || '',
        source: el.attr('data-source') || ''
      }, {priority: 'event'});
    }
    $(document).on('click', '.lineage-node[data-node]', function() {
      exploreNode($(this));
    });
    $(document).on('keydown', '.lineage-node[data-node]', function(event) {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault();
        exploreNode($(this));
      }
    });

    /* Choosing another candidate for an ambiguous name. */
    $(document).on('change', 'select.candidate-pick', function() {
      Shiny.setInputValue('pick_candidate',
        {input: $(this).attr('data-input'), id: $(this).val()}, {priority: 'event'});
    });

    /* Clicking an example pair fills and runs the pairwise comparison. */
    $(document).on('click', '.example-link[data-a]', function(event) {
      event.preventDefault();
      Shiny.setInputValue('example_pair',
        {a: $(this).attr('data-a'), b: $(this).attr('data-b')}, {priority: 'event'});
    });

    /* Pictures of the compared taxa, from Wikipedia, fetched by the browser
       (the app server sends no request). As in Phylosaur, the article only
       counts when its Wikidata item carries this exact scientific name (P225),
       so a homonym or an unrelated page never supplies the picture. */
    var taxonImageCache = {};
    function fetchJson(url) {
      return fetch(url).then(function(r) { return r.ok ? r.json() : null; })
                       .catch(function() { return null; });
    }
    function taxonImage(name) {
      var key = name.toLowerCase();
      if (taxonImageCache[key]) return taxonImageCache[key];
      var q = new URLSearchParams({action: 'query', titles: name, redirects: '1',
        prop: 'pageimages|pageprops', pithumbsize: '320', format: 'json', origin: '*'});
      var request = fetchJson('https://en.wikipedia.org/w/api.php?' + q).then(function(data) {
        var pages = Object.values((data && data.query && data.query.pages) || {}).filter(function(p) {
          return p.thumbnail && p.pageprops && p.pageprops.wikibase_item &&
                 !('disambiguation' in p.pageprops);
        });
        if (!pages.length) return null;
        var ids = pages.map(function(p) { return p.pageprops.wikibase_item; });
        var w = new URLSearchParams({action: 'wbgetentities', ids: ids.join('|'),
          props: 'claims', format: 'json', origin: '*'});
        return fetchJson('https://www.wikidata.org/w/api.php?' + w).then(function(wd) {
          var names = function(p) {
            var e = wd && wd.entities && wd.entities[p.pageprops.wikibase_item];
            return ((e && e.claims && e.claims.P225) || []).filter(function(c) {
              return c.rank !== 'deprecated' && c.mainsnak && c.mainsnak.snaktype === 'value';
            }).map(function(c) { return String(c.mainsnak.datavalue.value).trim().toLowerCase(); });
          };
          /* A monotypic genus often shares its article with its only species. */
          var ownBinomial = function(n) { var w = n.split(/\\s+/); return w.length === 2 && w[0] === key; };
          var page = pages.find(function(p) { return names(p).indexOf(key) >= 0; }) ||
                     pages.find(function(p) { return names(p).some(ownBinomial); });
          return page ? {src: page.thumbnail.source, title: page.title,
            url: 'https://en.wikipedia.org/wiki/' + encodeURIComponent(page.title.replace(/ /g, '_'))} : null;
        });
      }).then(function(found) { return found || taxonImageFromWikidata(name); });
      taxonImageCache[key] = request;
      return request;
    }
    /* Fallback when the article is not about the taxon item itself (the
       article Human belongs to the item for people, not to Homo sapiens): the
       Wikidata item whose scientific name (P225) is exactly this name, with
       its image (P18) and, when there is one, its English article. */
    function taxonImageFromWikidata(name) {
      var key = name.toLowerCase();
      var q = new URLSearchParams({action: 'query', list: 'search', srlimit: '3',
        srsearch: 'haswbstatement:\"P225=' + name + '\"', format: 'json', origin: '*'});
      return fetchJson('https://www.wikidata.org/w/api.php?' + q).then(function(data) {
        var ids = ((data && data.query && data.query.search) || []).map(function(h) { return h.title; });
        if (!ids.length) return null;
        var w = new URLSearchParams({action: 'wbgetentities', ids: ids.join('|'),
          props: 'claims|sitelinks', sitefilter: 'enwiki', format: 'json', origin: '*'});
        return fetchJson('https://www.wikidata.org/w/api.php?' + w).then(function(wd) {
          var item = ids.map(function(id) { return wd && wd.entities && wd.entities[id]; }).find(function(e) {
            var c = (e && e.claims) || {};
            return (c.P225 || []).some(function(x) {
              return x.mainsnak && x.mainsnak.datavalue && String(x.mainsnak.datavalue.value).toLowerCase() === key;
            }) && (c.P18 || []).some(function(x) { return x.mainsnak && x.mainsnak.datavalue; });
          });
          if (!item) return null;
          var file = item.claims.P18.find(function(x) { return x.mainsnak && x.mainsnak.datavalue; }).mainsnak.datavalue.value;
          var wiki = item.sitelinks && item.sitelinks.enwiki && item.sitelinks.enwiki.title;
          return {src: 'https://commons.wikimedia.org/wiki/Special:FilePath/' + encodeURIComponent(file) + '?width=320',
            title: name,
            url: wiki ? 'https://en.wikipedia.org/wiki/' + encodeURIComponent(wiki.replace(/ /g, '_'))
                      : 'https://www.wikidata.org/wiki/' + item.id};
        });
      });
    }
    function fillTaxonImage(fig) {
      fig.setAttribute('data-state', 'loading');
      taxonImage(fig.getAttribute('data-taxon')).then(function(info) {
        if (!info) { fig.setAttribute('data-state', 'none'); return; }
        var a = document.createElement('a');
        a.href = info.url; a.target = '_blank'; a.rel = 'noopener';
        var img = document.createElement('img');
        /* Not loading=lazy: the figure stays hidden until the picture loads, and
           a lazy image in a hidden figure would never load. */
        img.src = info.src; img.alt = info.title;
        img.onload = function() { fig.setAttribute('data-state', 'ok'); };
        img.onerror = function() { fig.setAttribute('data-state', 'none'); };
        a.appendChild(img);
        var cap = document.createElement('figcaption');
        var credit = document.createElement('a');
        credit.href = info.url; credit.target = '_blank'; credit.rel = 'noopener';
        credit.textContent = 'Wikipedia';
        cap.appendChild(credit);
        fig.insertBefore(a, fig.firstChild);
        fig.appendChild(cap);
      });
    }
    new MutationObserver(function() {
      document.querySelectorAll('figure.taxon-image:not([data-state])').forEach(fillTaxonImage);
    }).observe(document.body, {childList: true, subtree: true});

    Shiny.addCustomMessageHandler('copy_text', function(msg) {
      if (navigator.clipboard) { navigator.clipboard.writeText(msg.text); }
    });

    /* Once a tool is shown (by a click, a share link or nav_select()),
       close the navbar menus, and on phones fold the navbar away. */
    $(document).on('shown.bs.tab', '.navbar [data-bs-toggle=\"tab\"], .navbar [data-toggle=\"tab\"]', function() {
      var nav = $(this).closest('.navbar');
      nav.find('.dropdown-toggle').each(function() {
        var dd = window.bootstrap && bootstrap.Dropdown.getInstance(this);
        if (dd) dd.hide();
      });
      nav.find('.dropdown-menu.show').removeClass('show');
      nav.find('.dropdown-toggle.show').removeClass('show').attr('aria-expanded', 'false');
      var open = nav.find('.navbar-collapse.show');
      if (open.length && window.bootstrap) bootstrap.Collapse.getOrCreateInstance(open[0]).hide();
    });
  ")),

  # Settings shared by every tab
  div(class = "settings-bar",
      div(class = "settings-item metric-item",
          selectInput("metric", i18n$t("Distance metric"),
                      choices = metric_choices(), selected = "reciprocal", width = "100%")
      ),
      div(class = "settings-item source-item",
          selectInput("source", i18n$t("Taxonomic source"),
                      choices = SOURCE_CHOICES, selected = DEFAULT_SOURCE, width = "100%")
      ),
      div(class = "settings-item within-item",
          textInput("within", i18n$t("Restrict names to clade (optional)"),
                    placeholder = i18n_plain("e.g. Animalia"), width = "100%")
      ),
      div(class = "settings-item formula-item",
          textOutput("metric_formula", container = function(...) div(..., class = "metric-formula"))
      ),
      div(class = "settings-item status-item",
          uiOutput("server_status")
      ),
      uiOutput("source_fallback", class = "settings-item fallback-item"),
      div(class = "settings-item citation-item",
          uiOutput("source_citation")
      )
  )
)

# Brand: hex logo (light or dark variant), name and version, as on the website.
app_brand <- tags$span(
  class = "app-brand d-inline-flex align-items-center gap-2",
  tags$img(src = "taxodist_sepia.png", class = "brand-logo logo-light", alt = "", width = "33", height = "38"),
  tags$img(src = "taxodist_dark.png", class = "brand-logo logo-dark", alt = "", width = "33", height = "38"),
  "taxodist"
)

# Language and light/dark mode, at the right of the navbar.
app_tools <- div(
  class = "navbar-tools",
  icon("globe", `aria-hidden` = "true"),
  tagAppendAttributes(
    selectInput("selected_language", NULL, choices = LANGUAGES, selectize = FALSE, width = "auto"),
    .cssSelector = "select", class = "lang-select", `aria-label` = i18n_plain("Language")
  ),
  input_dark_mode(id = "dark_mode_toggle"),
  tags$script(HTML(theme_toggle_js))
)

link_to <- function(href, ...) tags$a(href = href, target = "_blank", rel = "noopener", ...)

# Same footer as the website: version at the left, plain links at the right.
app_footer <- tags$footer(
  class = "app-footer container-fluid",
  div(class = "footer-row",
      div(class = "footer-meta", paste0("taxodist ", APP_VERSION)),
      tags$ul(class = "footer-links",
              tags$li(link_to("https://cran.r-project.org/package=taxodist", "R")),
              tags$li(link_to("https://pypi.org/project/taxodist/", "Python")),
              tags$li(link_to("https://platform.juliahub.com/ui/Packages/General/Taxodist/", "Julia")),
              tags$li(link_to("https://taxodist.github.io", i18n$t("Website"))),
              tags$li(link_to("https://github.com/rodrigosqrt3/taxodist-app", i18n$t("Source code"))),
              tags$li(link_to("https://taxodist.github.io/about.html#citation", i18n$t("Cite"))))
  )
)

ui <- page_navbar(
  title = app_brand,
  id = "main_tabs",
  selected = "pairwise",
  window_title = "taxodist web app: taxonomic hierarchy distances",
  theme = app_theme,
  lang = "en",
  fillable = FALSE,
  navbar_options = navbar_options(theme = "dark", collapsible = TRUE, underline = FALSE),
  header = app_top,
  footer = app_footer,

  # Tab values ("pairwise", "matrix", ...) are used by share links and
  # nav_select(); keep them stable when moving tabs between menus.
  nav_menu(i18n$t("Distances"), value = "menu_distances",

    # ── Tab 1: Pairwise Distance ──────────────────────────────────────────────
    nav_panel(i18n$t("Pairwise Distance"), value = "pairwise",
              tab_page("Distances", "Pairwise Distance",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Taxa")),
                             div(class = "p-3",
                                 textInput("pd_taxon_a", i18n$t("Taxon A"), placeholder = i18n_plain("e.g. Tyrannosaurus")),
                                 textInput("pd_taxon_b", i18n$t("Taxon B"), placeholder = i18n_plain("e.g. Velociraptor")),
                                 div(class = "d-flex gap-2 mt-3",
                                     actionButton("pd_run", i18n$t("Compute Distance"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("pd_example", i18n$t("Shuffle"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 div(class = "result-label mb-1", i18n$t("Try these:")),
                                 tags$small(
                                   lapply(seq_along(example_pairs), function(i) {
                                     pair <- example_pairs[[i]]
                                     tagList(
                                       if (i > 1) " • " else NULL,
                                       tags$a(class = "example-link", href = "#",
                                              `data-a` = pair[1], `data-b` = pair[2],
                                              paste(pair, collapse = " / "))
                                     )
                                   })
                                 )
                             )
                           )
                    ),
                    column(8,
                           uiOutput("pd_result_ui")
                    )
                  ),
                  fluidRow(
                    class = "mt-3",
                    column(12,
                           uiOutput("pd_lineage_ui")
                    )
                  )
              )
    ),

    # ── Tab 2: Distance Matrix ────────────────────────────────────────────────
    nav_panel(i18n$t("Distance Matrix"), value = "matrix",
              tab_page("Distances", "Distance Matrix",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Taxa List")),
                             div(class = "p-3",
                                 textAreaInput("dm_taxa", i18n$t("Enter taxa (one per line or comma-separated)"),
                                               rows = 8,
                                               placeholder = "Tyrannosaurus\nVelociraptor\nSpinosaurus\nAllosaurus\nCarnotaurus"
                                 ),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("dm_run", i18n$t("Build Matrix"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("dm_example", i18n$t("Shuffle"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 taxa_upload_input("dm_upload"),
                                 uiOutput("dm_template_ui")
                             )
                           )
                    ),
                    column(8,
                           uiOutput("dm_result_ui")
                    )
                  )
              )
    ),

    # ── Tab 3: Between Groups ─────────────────────────────────────────────────
    nav_panel(i18n$t("Between Groups"), value = "groups",
              tab_page("Distances", "Between Groups",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Two groups of taxa")),
                             div(class = "p-3",
                                 textAreaInput("bg_rows", i18n$t("Group 1 (rows)"), rows = 5,
                                               placeholder = "Tyrannosaurus\nTriceratops\nHomo"),
                                 textAreaInput("bg_cols", i18n$t("Group 2 (columns)"), rows = 5,
                                               placeholder = "Velociraptor\nGallus\nQuercus"),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("bg_run", i18n$t("Compare Groups"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("bg_example", i18n$t("Shuffle"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 div(class = "text-muted fst-italic small",
                                     i18n$t("Distances from each taxon in group 1 to each taxon in group 2, for example from community members to reference taxa."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("bg_result_ui")
                    )
                  )
              )
    ),

    # ── Tab 4: Closest Relative ───────────────────────────────────────────────
    nav_panel(i18n$t("Closest Relative"), value = "closest",
              tab_page("Distances", "Closest Relative",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Query")),
                             div(class = "p-3",
                                 textInput("cr_query", i18n$t("Query Taxon"), placeholder = i18n_plain("e.g. Tyrannosaurus")),
                                 textAreaInput("cr_candidates", i18n$t("Candidate Taxa (one per line or comma-separated)"),
                                               rows = 6,
                                               placeholder = "Velociraptor\nTriceratops\nBrachiosaurus\nAllosaurus"
                                 ),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("cr_run", i18n$t("Find Closest"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("cr_example", i18n$t("Shuffle"),
                                                  class = "btn btn-outline-secondary")
                                 )
                             )
                           )
                    ),
                    column(8,
                           uiOutput("cr_result_ui")
                    )
                  )
              )
    )
  ),

  nav_menu(i18n$t("Communities"), value = "menu_communities",

    # ── Tab 5: Taxonomic Distinctness ─────────────────────────────────────────
    nav_panel(i18n$t("Distinctness"), value = "distinct",
              tab_page("Communities", "Distinctness",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Samples")),
                             div(class = "p-3",
                                 textAreaInput("td_taxa", i18n$t("Taxa of one sample (one per line or comma-separated)"),
                                               rows = 6,
                                               placeholder = "Tyrannosaurus\nVelociraptor\nTriceratops\nHomo\nCanis\nGallus"),
                                 taxa_upload_input("td_upload", "Or upload a samples × taxa CSV"),
                                 uiOutput("td_upload_ui"),
                                 textAreaInput("td_master", i18n$t("Master list for the test (optional)"),
                                               rows = 5,
                                               placeholder = "Tyrannosaurus\nVelociraptor\nTriceratops\nHomo\nCanis\nGallus\nQuercus\nDrosophila"),
                                 fluidRow(
                                   column(7, selectInput("td_metric", i18n$t("Metric"),
                                                         choices = metric_choices(), selected = "ranked", width = "100%")),
                                   column(5, selectInput("td_iter", i18n$t("Random draws"),
                                                         choices = c(199, 499, 999), selected = 499, width = "100%"))
                                 ),
                                 numericInput("td_seed", i18n$t("Random seed"), value = 1, min = 1, step = 1, width = "100%"),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("td_run", i18n$t("Compute Distinctness"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("td_example", i18n$t("Example"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 uiOutput("td_template_ui"),
                                 div(class = "text-muted fst-italic small mt-2",
                                     i18n$t("CSV: one row per sample, the first column with sample names and one column per taxon (abundances or 0/1). A long table with columns sample and taxon also works."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("td_result_ui")
                    )
                  )
              )
    ),

    # ── Tab: Community analyses ───────────────────────────────────────────────
    nav_panel(i18n$t("Community analyses"), value = "community",
              tab_page("Communities", "Community analyses",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Community table")),
                             div(class = "p-3",
                                 taxa_upload_input("ca_upload", "Or upload a samples × taxa CSV"),
                                 textAreaInput("ca_text", i18n$t("Or paste the CSV here"), rows = 5,
                                               placeholder = "sample,Homo,Canis,Gallus\nsite1,1,0,3\nsite2,0,2,1"),
                                 uiOutput("ca_data_ui"),
                                 textAreaInput("ca_pool", i18n$t("Species pool for the null model (optional)"),
                                               rows = 3, placeholder = "Homo\nCanis\nGallus\nQuercus\nApis"),
                                 fluidRow(
                                   column(6, selectInput("ca_index", i18n$t("Dissimilarity index"),
                                                         choices = c("Γ+ (Gamma+)" = "gamma_plus", "Θ+ (Theta+)" = "theta_plus"),
                                                         selected = "gamma_plus", width = "100%")),
                                   column(6, selectInput("ca_ses_index", i18n$t("Effect size"),
                                                         choices = c("NRI (MPD)" = "mpd", "NTI (MNTD)" = "mntd"),
                                                         selected = "mpd", width = "100%"))
                                 ),
                                 fluidRow(
                                   column(7, selectInput("ca_null", i18n$t("Null model"),
                                                         choices = c("Species pool" = "pool", "Independent swap" = "independent_swap"),
                                                         selected = "pool", width = "100%")),
                                   column(5, selectInput("ca_iter", i18n$t("Random communities"),
                                                         choices = SES_ITERATIONS, selected = 499L, width = "100%"))
                                 ),
                                 checkboxInput("ca_weighted", i18n$t("Weight by abundance"), value = FALSE),
                                 numericInput("ca_seed", i18n$t("Random seed"), value = 1, min = 1, step = 1, width = "100%"),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("ca_run", i18n$t("Run analyses"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("ca_example", i18n$t("Example"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 uiOutput("ca_template_ui"),
                                 div(class = "text-muted fst-italic small mt-2",
                                     i18n$t("CSV: one row per sample, the first column with sample names and one column per taxon (abundances or 0/1). A long table with columns sample and taxon also works."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("ca_result_ui")
                    )
                  )
              )
    )
  ),

    # ── Tab: Compare sources ──────────────────────────────────────────────────
    nav_panel(i18n$t("Compare sources"), value = "compare",
              tab_page(NULL, "Compare sources",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Taxa and sources")),
                             div(class = "p-3",
                                 textAreaInput("cs_taxa", i18n$t("Enter taxa (one per line or comma-separated)"),
                                               rows = 8,
                                               placeholder = "Homo\nCanis\nGallus\nDanio\nDrosophila\nQuercus"),
                                 checkboxGroupInput("cs_sources", i18n$t("Sources to compare (two or three)"),
                                                    choices = SOURCE_CHOICES, selected = SOURCE_IDS),
                                 fluidRow(
                                   column(7, selectInput("cs_metric", i18n$t("Metric"),
                                                         choices = metric_choices(), selected = "reciprocal", width = "100%")),
                                   column(5, selectInput("cs_perm", i18n$t("Mantel permutations"),
                                                         choices = COMPARE_PERMUTATIONS, selected = 999L, width = "100%"))
                                 ),
                                 numericInput("cs_seed", i18n$t("Random seed"), value = 1, min = 1, step = 1, width = "100%"),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("cs_run", i18n$t("Compare Sources"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("cs_example", i18n$t("Example"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 div(class = "text-muted fst-italic small",
                                     i18n$t("Each name is looked up in every selected source, so enter names rather than identifiers. The clade restriction is not used here. Several sources can take a minute."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("cs_result_ui")
                    )
                  )
              )
    ),

  nav_menu(i18n$t("Names and lineages"), value = "menu_lineages",

    # ── Tab 6: Lineage Explorer ───────────────────────────────────────────────
    nav_panel(i18n$t("Lineage Explorer"), value = "lineage",
              tab_page("Names and lineages", "Lineage Explorer",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Taxon")),
                             div(class = "p-3",
                                 textInput("le_taxon", i18n$t("Taxon name"), placeholder = i18n_plain("e.g. Homo sapiens")),
                                 actionButton("le_run", i18n$t("Get Lineage"),
                                              class = "btn btn-primary w-100 mt-2"),
                                 hr(class = "section-divider"),
                                 textInput("le_clade_check", i18n$t("Check clade membership"),
                                           placeholder = i18n_plain("e.g. Amniota")),
                                 actionButton("le_member_run", i18n$t("Check"),
                                              class = "btn btn-outline-secondary w-100 mt-1"),
                                 hr(class = "section-divider"),
                                 div(class = "text-muted fst-italic small",
                                     i18n$t("Tip: click any node of a lineage to explore that clade."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("le_result_ui")
                    )
                  )
              )
    ),

    # ── Tab 7: Search Database ─────────────────────────────────────────────
    nav_panel(i18n$t("Search Database"), value = "search",
              tab_page("Names and lineages", "Search Database",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Search Taxonomicon")),
                             div(class = "p-3",
                                 textInput("sd_taxon", i18n$t("Taxon name"), placeholder = i18n_plain("e.g. Bacteria")),
                                 actionButton("sd_run", i18n$t("Search"),
                                              class = "btn btn-primary w-100 mt-2"),
                                 hr(class = "section-divider"),
                                 div(class = "text-muted small",
                                     i18n$t("Find the numeric ID of an ambiguous name (a homonym or a historical rank) in The Taxonomicon. The ID can replace the name in any other tab."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("sd_result_ui")
                    )
                  )
              )
    ),

    # ── Tab 8: Coverage Check ─────────────────────────────────────────────────
    nav_panel(i18n$t("Coverage Check"), value = "coverage",
              tab_page("Names and lineages", "Coverage Check",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Taxa to Check")),
                             div(class = "p-3",
                                 textAreaInput("cc_taxa", i18n$t("Enter taxa (one per line or comma-separated)"),
                                               rows = 8,
                                               placeholder = "Tyrannosaurus\nVelociraptor\nFakeosaurus\nHomo"
                                 ),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("cc_run", i18n$t("Check Coverage"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("cc_example", i18n$t("Shuffle"),
                                                  class = "btn btn-outline-secondary")
                                 ),
                                 hr(class = "section-divider"),
                                 taxa_upload_input("cc_upload"),
                                 uiOutput("cc_template_ui")
                             )
                           )
                    ),
                    column(8,
                           uiOutput("cc_result_ui")
                    )
                  )
              )
    ),

    # ── Tab 9: Filter by Clade ────────────────────────────────────────────────
    nav_panel(i18n$t("Filter by Clade"), value = "filter",
              tab_page("Names and lineages", "Filter by Clade",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Filter Settings")),
                             div(class = "p-3",
                                 textAreaInput("fc_taxa", i18n$t("Taxa list (one per line or comma-separated)"),
                                               rows = 6,
                                               placeholder = "Tyrannosaurus\nTriceratops\nVelociraptor\nBrachiosaurus\nHomo"
                                 ),
                                 textInput("fc_clade", i18n$t("Clade to filter by"), placeholder = i18n_plain("e.g. Theropoda")),
                                 div(class = "d-flex gap-2 mt-2",
                                     actionButton("fc_run", i18n$t("Filter"),
                                                  class = "btn btn-primary flex-grow-1"),
                                     actionButton("fc_example", i18n$t("Shuffle"),
                                                  class = "btn btn-outline-secondary")
                                 )
                             )
                           )
                    ),
                    column(8,
                           uiOutput("fc_result_ui")
                    )
                  )
              )
    )
  ),

    # ── Tab 10: Analysis bundles ──────────────────────────────────────────────
    nav_panel(i18n$t("Bundles"), value = "bundles",
              tab_page(NULL, "Bundles",
                  fluidRow(
                    column(4,
                           card(
                             card_header(i18n$t("Reproduce an analysis")),
                             div(class = "p-3",
                                 fileInput("bu_file", i18n$t("Analysis bundle (JSON)"),
                                           accept = c(".json", "application/json"), width = "100%",
                                           buttonLabel = gsub("<.*?>", "", i18n$t("Browse...")),
                                           placeholder = gsub("<.*?>", "", i18n$t("No file selected"))),
                                 fileInput("bu_compare", i18n$t("Compare with another bundle (optional)"),
                                           accept = c(".json", "application/json"), width = "100%",
                                           buttonLabel = gsub("<.*?>", "", i18n$t("Browse...")),
                                           placeholder = gsub("<.*?>", "", i18n$t("No file selected"))),
                                 hr(class = "section-divider"),
                                 div(class = "text-muted fst-italic small",
                                     i18n$t("A bundle (downloaded from the Distance Matrix tab or written by taxodist::write_taxodist_bundle()) stores the resolved names, their lineages, the metric and the distances. It is checked here without querying any source. Add a second bundle, for example the same analysis re-run later, to see what changed."))
                             )
                           )
                    ),
                    column(8,
                           uiOutput("bu_result_ui")
                    )
                  )
              )
    ),

  nav_spacer(),
  nav_item(app_tools)
)

# ── Server ────────────────────────────────────────────────────────────────────

server <- function(input, output, session) {

  # ── Language (per session) ──────────────────────────────────────────────────
  lang <- reactive({
    selected <- input$selected_language
    if (is.null(selected) || !selected %in% LANGUAGES) "en" else selected
  })

  # Helper for server-side generated text (renderUI/Plots), in the language of
  # this session only.
  tr <- reactive({
    language <- lang()
    function(msg, ...) {
      translated <- translate_text(msg, language)
      args <- list(...)
      if (length(args) > 0) return(do.call(sprintf, c(list(translated), args)))
      translated
    }
  })

  observeEvent(input$selected_language, {
    language <- lang()
    shiny.i18n::update_lang(language, session)
    session$sendCustomMessage("set_document_lang", list(lang = language))

    txt <- function(x) translate_text(x, language)

    updateTextInput(session, "pd_taxon_a", label = txt("Taxon A"), placeholder = txt("e.g. Tyrannosaurus"))
    updateTextInput(session, "pd_taxon_b", label = txt("Taxon B"), placeholder = txt("e.g. Velociraptor"))
    updateActionButton(session, "pd_run", label = txt("Compute Distance"))
    updateActionButton(session, "pd_example", label = txt("Shuffle"))

    updateTextAreaInput(session, "dm_taxa", label = txt("Enter taxa (one per line or comma-separated)"))
    updateActionButton(session, "dm_run", label = txt("Build Matrix"))
    updateActionButton(session, "dm_example", label = txt("Shuffle"))

    updateTextAreaInput(session, "bg_rows", label = txt("Group 1 (rows)"))
    updateTextAreaInput(session, "bg_cols", label = txt("Group 2 (columns)"))
    updateActionButton(session, "bg_run", label = txt("Compare Groups"))
    updateActionButton(session, "bg_example", label = txt("Shuffle"))

    updateTextInput(session, "cr_query", label = txt("Query Taxon"), placeholder = txt("e.g. Tyrannosaurus"))
    updateTextAreaInput(session, "cr_candidates", label = txt("Candidate Taxa (one per line or comma-separated)"))
    updateActionButton(session, "cr_run", label = txt("Find Closest"))
    updateActionButton(session, "cr_example", label = txt("Shuffle"))

    updateTextAreaInput(session, "td_taxa", label = txt("Taxa of one sample (one per line or comma-separated)"))
    updateTextAreaInput(session, "td_master", label = txt("Master list for the test (optional)"))
    updateSelectInput(session, "td_metric", label = txt("Metric"),
                      choices = metric_choices(txt), selected = isolate(input$td_metric) %or% "ranked")
    updateSelectInput(session, "td_iter", label = txt("Random draws"))
    updateNumericInput(session, "td_seed", label = txt("Random seed"))
    updateActionButton(session, "td_run", label = txt("Compute Distinctness"))
    updateActionButton(session, "td_example", label = txt("Example"))

    updateTextInput(session, "le_taxon", label = txt("Taxon name"), placeholder = txt("e.g. Homo sapiens"))
    updateActionButton(session, "le_run", label = txt("Get Lineage"))
    updateTextInput(session, "le_clade_check", label = txt("Check clade membership"), placeholder = txt("e.g. Amniota"))
    updateActionButton(session, "le_member_run", label = txt("Check"))

    updateTextInput(session, "sd_taxon", label = txt("Taxon name"), placeholder = txt("e.g. Bacteria"))
    updateActionButton(session, "sd_run", label = txt("Search"))

    updateTextAreaInput(session, "cc_taxa", label = txt("Enter taxa (one per line or comma-separated)"))
    updateActionButton(session, "cc_run", label = txt("Check Coverage"))
    updateActionButton(session, "cc_example", label = txt("Shuffle"))

    updateTextAreaInput(session, "fc_taxa", label = txt("Taxa list (one per line or comma-separated)"))
    updateTextInput(session, "fc_clade", label = txt("Clade to filter by"), placeholder = txt("e.g. Theropoda"))
    updateActionButton(session, "fc_run", label = txt("Filter"))
    updateActionButton(session, "fc_example", label = txt("Shuffle"))

    updateTextAreaInput(session, "ca_text", label = txt("Or paste the CSV here"))
    updateTextAreaInput(session, "ca_pool", label = txt("Species pool for the null model (optional)"))
    updateSelectInput(session, "ca_index", label = txt("Dissimilarity index"))
    updateSelectInput(session, "ca_ses_index", label = txt("Effect size"))
    updateSelectInput(session, "ca_null", label = txt("Null model"),
                      choices = stats::setNames(c("pool", "independent_swap"),
                                                c(txt("Species pool"), txt("Independent swap"))),
                      selected = isolate(input$ca_null) %or% "pool")
    updateSelectInput(session, "ca_iter", label = txt("Random communities"))
    updateCheckboxInput(session, "ca_weighted", label = txt("Weight by abundance"))
    updateNumericInput(session, "ca_seed", label = txt("Random seed"))
    updateActionButton(session, "ca_run", label = txt("Run analyses"))
    updateActionButton(session, "ca_example", label = txt("Example"))

    updateTextAreaInput(session, "cs_taxa", label = txt("Enter taxa (one per line or comma-separated)"))
    updateCheckboxGroupInput(session, "cs_sources", label = txt("Sources to compare (two or three)"))
    updateSelectInput(session, "cs_metric", label = txt("Metric"),
                      choices = metric_choices(txt), selected = isolate(input$cs_metric) %or% "reciprocal")
    updateSelectInput(session, "cs_perm", label = txt("Mantel permutations"))
    updateNumericInput(session, "cs_seed", label = txt("Random seed"))
    updateActionButton(session, "cs_run", label = txt("Compare Sources"))
    updateActionButton(session, "cs_example", label = txt("Example"))

    updateSelectInput(session, "source", label = txt("Taxonomic source"))
    updateSelectInput(session, "metric", label = txt("Distance metric"),
                      choices = metric_choices(txt), selected = metric())
    updateTextInput(session, "within", label = txt("Restrict names to clade (optional)"),
                    placeholder = txt("e.g. Animalia"))

    session$sendCustomMessage("translate_file_inputs", list(
      browse  = txt("Browse..."),
      no_file = txt("No file selected")
    ))
  })

  # ── Global settings ─────────────────────────────────────────────────────────

  metric <- reactiveVal("reciprocal")
  observeEvent(input$metric, {
    if (input$metric %in% METRICS) metric(input$metric)
  })

  current_within <- function() normalize_name(isolate(input$within) %or% "")

  # Taxonomic source of the next queries; every query records its source, so
  # results of different sources are never mixed.
  selected_source <- reactive({
    source <- input$source
    if (valid_source(source)) source else DEFAULT_SOURCE
  })
  current_source <- function() isolate(selected_source())
  source_name <- function(source) source_info(source)$name
  # Name of the source of a resolution, with the Open Tree Taxonomy version.
  res_source_name <- function(res) {
    name <- attr(res, "source", exact = TRUE)
    if (is.character(name) && length(name) == 1L && !is.na(name) && nzchar(name)) name
    else source_name(resolution_source(res))
  }

  # Candidates chosen by the user for ambiguous names, per source
  # ("<source>\r<name>" -> identifier).
  overrides <- reactiveVal(list())
  override_key <- function(source, name) paste0(source, "\r", name)
  overrides_for <- function(source) {
    chosen <- overrides()
    prefix <- override_key(source, "")
    keep <- startsWith(names(chosen) %or% character(0), prefix)
    stats::setNames(chosen[keep], substring(names(chosen)[keep], nchar(prefix) + 1L))
  }
  observeEvent(input$pick_candidate, {
    pick <- input$pick_candidate
    req(is.character(pick$input), is.character(pick$id), is_any_source_id(pick$id))
    source <- source_of_id(pick$id) %or% "taxonomicon"
    chosen <- overrides()
    chosen[[override_key(source, pick$input)]] <- pick$id
    overrides(chosen)
  })
  observeEvent(input$reset_picks, overrides(list()))

  server_up <- reactiveVal(NA)
  observe({
    invalidateLater(SERVER_CHECK_SECONDS * 1000)
    server_up(source_up(selected_source()))
  })
  network_for <- function(source) {
    function(force = FALSE) {
      up <- source_up(source, force)
      if (identical(source, current_source())) server_up(up)
      up
    }
  }
  network <- network_for("taxonomicon")

  # Resolve names (or identifiers) in `source` with the shared memo, the
  # session's candidate choices, and the server check.
  resolve <- function(taxa, within = NULL, source = current_source()) {
    if (!valid_source(source)) source <- DEFAULT_SOURCE
    resolve_cached(taxa, within = within, overrides = overrides_for(source),
                   network = network_for(source), source = source)
  }

  output$metric_formula <- renderText({
    tr()(METRIC_FORMULAS[[metric()]])
  })
  # These outputs are hidden while empty, so they must render while hidden.
  outputOptions(output, "metric_formula", suspendWhenHidden = FALSE)

  output$server_status <- renderUI({
    up <- server_up()
    source <- selected_source()
    name <- source_name(source)
    if (is.na(up)) {
      div(class = "server-status", span(class = "status-dot"), tr()("Checking %s…", name))
    } else if (up) {
      div(class = "server-status online", title = source_info(source)$url,
          span(class = "status-dot"), tr()("%s is online", name))
    } else {
      div(class = "server-status offline", role = "status",
          title = tr()("Only names already in the app's cache can be used until the server is back."),
          span(class = "status-dot"), tr()("%s is unreachable", name))
    }
  })

  # When the selected source is unreachable: say that cached names still work
  # and offer the other sources with one click.
  output$source_fallback <- renderUI({
    if (!identical(server_up(), FALSE)) return(NULL)
    source <- selected_source()
    others <- setdiff(SOURCE_IDS, source)
    div(class = "source-fallback", role = "status", `aria-live` = "polite",
        div(class = "fallback-text",
            icon("plug-circle-xmark"),
            tags$b(tr()("%s is unreachable right now.", source_name(source))), " ",
            tr()("Names already in the app's cache still work. To query other names, switch to another source:")),
        div(class = "fallback-actions",
            lapply(others, function(s) {
              actionButton(paste0("use_source_", s), tr()("Use %s", source_name(s)), class = "btn btn-primary btn-sm")
            })))
  })
  outputOptions(output, "source_fallback", suspendWhenHidden = FALSE)
  lapply(SOURCE_IDS, function(s) {
    observeEvent(input[[paste0("use_source_", s)]], {
      updateSelectInput(session, "source", selected = s)
      showNotification(tr()("Taxonomic source switched to %s.", source_name(s)),
                       type = "message", duration = 4)
    }, ignoreInit = TRUE)
  })

  # Citation required by the selected source (from taxo_sources()).
  output$source_citation <- renderUI({
    info <- source_info(selected_source())
    tagList(
      icon("quote-left"), " ",
      tags$b(tr()("Cite the source:")), " ", info$citation, " ",
      tags$a(href = info$url, target = "_blank", rel = "noopener", info$url)
    )
  })

  # ── Shared rendering helpers ────────────────────────────────────────────────

  with_loading <- function(expr) {
    session$sendCustomMessage("show_loading", list())
    on.exit(session$sendCustomMessage("hide_loading", list()))
    expr
  }

  # Empty state of a results column: what to do to get a result.
  placeholder <- function(text = tr()("Results will appear here.")) {
    div(class = "empty-state", text)
  }

  # Empty figures that the browser fills with a Wikipedia picture of each
  # taxon (see taxonImage() in the page script); the row stays hidden until
  # a picture loads. The name is the last node of the lineage, so an
  # identifier typed by the user also gets its picture.
  taxon_images <- function(res, rows = seq_len(nrow(res))) {
    rows <- rows[!is.na(rows)]
    rows <- rows[vapply(rows, function(i) length(res$lineage[[i]]) > 0L, logical(1))]
    if (!length(rows)) return(NULL)
    names <- vapply(rows, function(i) { l <- res$lineage[[i]]; l[[length(l)]] }, character(1))
    keep <- !duplicated(names)
    div(class = "taxon-images",
        lapply(which(keep), function(k) tags$figure(
          class = "taxon-image", `data-taxon` = names[k],
          tags$figcaption(class = "taxon-image-name", sci(names[k], terminal_rank(res, rows[k]))))))
  }

  error_notice <- function(message, title = tr()("The analysis could not be completed.")) {
    div(class = "data-quality-notice notice-error", role = "alert",
        icon("triangle-exclamation"), tags$b(title), tags$br(),
        tags$span(style = "white-space: pre-line;", clean_message(message)))
  }

  offline_notice <- function(name = source_name("taxonomicon")) {
    div(class = "data-quality-notice notice-offline", role = "alert",
        icon("plug-circle-xmark"), tags$b(tr()("%s could not be reached.", name)), tags$br(),
        tr()("Only names already in the app's cache can be used until the server is back. Please try again later."))
  }

  status_label <- function(status) {
    switch(status,
           resolved = tr()("Resolved"),
           ambiguous = tr()("Ambiguous"),
           unresolved = tr()("Not found"),
           retrieval_error = tr()("Not retrieved"),
           status)
  }

  # Not found (absent from The Taxonomicon or outside the clade restriction)
  # and not retrieved (server unreachable) are reported separately.
  resolution_notice <- function(res) {
    unresolved <- res$input[res$status == "unresolved"]
    failed <- res$input[res$status == "retrieval_error"]
    name <- source_name(resolution_source(res))
    tagList(
      if (length(unresolved) > 0L) div(
        class = "data-quality-notice",
        tags$b(tr()("Not found: ")),
        paste(unique(unresolved), collapse = ", "),
        tags$br(),
        tr()("These names are not in %s, or not inside the clade set under “Restrict names to clade”. Check the spelling or try another taxonomic source.", name)
      ),
      if (length(failed) > 0L) div(
        class = "data-quality-notice notice-offline",
        icon("plug-circle-xmark"),
        tags$b(tr()("Not retrieved: ")),
        paste(unique(failed), collapse = ", "),
        tags$br(),
        tr()("%s could not be reached, so these names were not checked. Please try again later.", name)
      )
    )
  }

  # Source of a resolution, its retrieval date and the citation it requires.
  source_note <- function(res) {
    info <- source_info(resolution_source(res))
    name <- res_source_name(res)
    # Lineages supplied by the user (e.g. in a bundle) have no citation.
    known <- startsWith(name, info$name)
    retrieved <- attr(res, "retrieved_at", exact = TRUE)
    div(class = "source-note",
        icon("book"), " ",
        tags$b(tr()("Source:")), " ", name,
        if (is.character(retrieved) && length(retrieved) == 1L && !is.na(retrieved))
          paste0(" — ", tr()("retrieved %s", retrieved)),
        if (known) tagList(tags$br(), tr()("Cite the source:"), " ", info$citation))
  }

  candidate_select <- function(input_name, candidates, selected_id) {
    options <- lapply(seq_len(nrow(candidates)), function(j) {
      tags$option(value = candidates$id[[j]],
                  selected = if (identical(candidates$id[[j]], selected_id)) NA else NULL,
                  sprintf("%s — ID %s", candidates$name[[j]], candidates$id[[j]]))
    })
    tags$select(class = "form-select form-select-sm candidate-pick",
                `data-input` = input_name,
                `aria-label` = tr()("Choose the entry for %s", input_name),
                options)
  }

  # Table of taxo_resolve() results with status colours and, for ambiguous
  # names, a choice among the candidates.
  audit_ui <- function(res, pickable = TRUE, within = "") {
    counts <- table(factor(res$status, levels = c("resolved", "ambiguous", "unresolved", "retrieval_error")))
    res_source <- resolution_source(res)
    chosen <- intersect(names(overrides_for(res_source)), res$input)
    rows <- lapply(seq_len(nrow(res)), function(i) {
      status <- res$status[[i]]
      candidates <- res$candidates[[i]]
      n_candidates <- res$n_candidates[[i]]
      candidate_cell <- if (pickable && identical(status, "ambiguous") && nrow(candidates) > 1L) {
        candidate_select(res$input[[i]], candidates, res$id[[i]])
      } else if (n_candidates > 0L) {
        as.character(n_candidates)
      } else {
        "—"
      }
      tags$tr(
        tags$td(class = "taxon-cell", sci(res$input[[i]], terminal_rank(res, i))),
        tags$td(span(class = paste0("status-pill status-", status), status_label(status)),
                if (res$input[[i]] %in% chosen) span(class = "status-chosen", tr()("chosen"))),
        tags$td(class = "taxon-cell", if (is.na(res$resolved_name[[i]])) "—" else sci(res$resolved_name[[i]], terminal_rank(res, i))),
        tags$td(class = "mono", if (is.na(res$id[[i]])) "—" else res$id[[i]]),
        tags$td(class = "mono", if (is.na(res$lineage_depth[[i]])) "—" else res$lineage_depth[[i]]),
        tags$td(candidate_cell)
      )
    })
    needs_attention <- any(res$status != "resolved")
    tags$details(
      class = "audit", open = if (needs_attention) NA else NULL,
      tags$summary(
        tr()("Name resolution"),
        span(class = "audit-counts",
             tr()("%d resolved · %d ambiguous · %d not found · %d not retrieved",
                  counts[["resolved"]], counts[["ambiguous"]], counts[["unresolved"]],
                  counts[["retrieval_error"]]))
      ),
      div(class = "px-3 pb-2",
          source_note(res),
          if (nzchar(within)) div(class = "result-meta mb-2",
                                  icon("filter"), " ", tr()("Names restricted to %s.", within)),
          if (pickable && counts[["ambiguous"]] > 0L) div(class = "result-meta mb-2",
              tr()("Ambiguous names matched several entries; the first one is used. Choose another entry in the last column.")),
          div(style = "overflow-x:auto;",
              tags$table(
                class = "table table-sm audit-table",
                tags$thead(tags$tr(
                  tags$th(tr()("Input")), tags$th(tr()("Status")), tags$th(tr()("Resolved name")),
                  tags$th(if (identical(res_source, "taxonomicon")) tr()("Taxonomicon ID") else "ID"),
                  tags$th(tr()("Depth")), tags$th(tr()("Candidates"))
                )),
                tags$tbody(rows)
              )
          ),
          if (pickable && length(chosen) > 0L) div(class = "result-actions mb-2",
              actionButton("reset_picks", tr()("Reset chosen entries"),
                           class = "btn btn-outline-secondary btn-sm"))
      )
    )
  }

  # Clickable, keyboard-accessible lineage nodes with rank badges. Each node
  # carries its parent so that a click resolves homonyms inside the right
  # clade; the terminal node carries its Taxonomicon ID.
  lineage_nodes <- function(lineage, classes = rep("lineage-node", length(lineage)),
                            ranks = NULL, terminal_id = NA_character_, source = DEFAULT_SOURCE) {
    if (is.null(ranks) || length(ranks) != length(lineage)) ranks <- rep(NA_character_, length(lineage))
    lapply(seq_along(lineage), function(i) {
      rank <- ranks[[i]]
      label <- tr()("Explore %s", lineage[i])
      if (!is.na(rank)) label <- paste0(label, " (", rank, ")")
      badge <- if (!is.na(rank) && !identical(tolower(rank), "clade")) {
        span(class = paste("rank-badge", if (rank_is_standard(rank)) "rank-standard"), rank)
      }
      tagList(
        if (i > 1) span(class = "lineage-arrow", `aria-hidden` = "true", "›") else NULL,
        span(class = paste(classes[i], if (isTRUE(name_is_italic(lineage[i], rank))) "sci"),
             role = "button", tabindex = "0",
             `data-node` = lineage[i],
             `data-parent` = if (i > 1) lineage[i - 1] else "",
             `data-id` = if (i == length(lineage) && !is.na(terminal_id)) terminal_id else "",
             `data-source` = source,
             title = label, `aria-label` = label,
             badge, lineage[i])
      )
    })
  }

  # Formatted matrix table, coloured by the numeric values (kept in hidden
  # columns), with NA and ∞ shown explicitly.
  matrix_dt <- function(mat) {
    n <- ncol(mat)
    display <- matrix(format_distance(mat, 5), nrow = nrow(mat), dimnames = dimnames(mat))
    finite_values <- mat[is.finite(mat)]
    top <- if (length(finite_values)) max(finite_values) else 1
    shade <- mat
    shade[!is.finite(shade)] <- top + 1
    colnames(shade) <- paste0(".value", seq_len(n))
    df <- data.frame(display, shade, check.names = FALSE, stringsAsFactors = FALSE)
    colnames(df)[seq_len(n)] <- colnames(mat)
    table <- datatable(
      df,
      options = list(pageLength = 20, dom = "tip", scrollX = TRUE,
                     columnDefs = list(list(visible = FALSE, targets = n + seq_len(n)))),
      class = "compact hover", selection = "none"
    )
    if (length(finite_values) > 0L && diff(range(finite_values)) > 0) {
      cuts <- seq(min(finite_values), max(finite_values), length.out = 5)[2:4]
      table_colors <- if (identical(input$dark_mode_toggle, "dark")) {
        c("#493522", "#3d3025", "#332a23", "#2a241f")
      } else {
        c("#d9c9b0", "#e8dcc8", "#f0e8d8", "#faf6ee")
      }
      table <- formatStyle(table, columns = seq_len(n), valueColumns = n + seq_len(n),
                           background = styleInterval(cuts, table_colors),
                           color = plot_palette()$ink)
    }
    table
  }

  metric_name <- function(m) tr()(METRIC_LABELS[[m]])

  # ── Share links ─────────────────────────────────────────────────────────────

  app_url <- function(params) {
    cd <- session$clientData
    port <- if (nzchar(cd$url_port) && !cd$url_port %in% c("80", "443")) paste0(":", cd$url_port) else ""
    query <- paste(
      vapply(names(params), function(name) {
        paste0(name, "=", utils::URLencode(as.character(params[[name]]), reserved = TRUE))
      }, character(1)),
      collapse = "&"
    )
    paste0(cd$url_protocol, "//", cd$url_hostname, port, cd$url_pathname, "?", query)
  }

  share_button <- function(id) {
    actionButton(id, tr()("Share link"),
                 class = "btn btn-outline-secondary btn-sm")
  }

  show_share_modal <- function(params, within = "", source = DEFAULT_SOURCE) {
    params$metric <- metric()
    if (!identical(source, DEFAULT_SOURCE)) params$source <- source
    if (nzchar(within)) params$within <- within
    params$lang <- lang()
    url <- app_url(params)
    showModal(modalDialog(
      title = tr()("Share this result"),
      tags$p(tr()("Anyone opening this link will see the same query:")),
      tags$input(type = "text", class = "form-control", value = url, readonly = NA,
                 onclick = "this.select();", `aria-label` = tr()("Share this result")),
      footer = tagList(
        actionButton("share_copy", tr()("Copy"), class = "btn btn-primary"),
        modalButton(tr()("Close"))
      ),
      easyClose = TRUE
    ))
    share_text(url)
  }
  share_text <- reactiveVal(NULL)
  observeEvent(input$share_copy, {
    session$sendCustomMessage("copy_text", list(text = share_text()))
    showNotification(tr()("Link copied."), type = "message", duration = 3)
  })

  # ── Dynamic UI Elements ─────────────────────────────────────────────────────

  output$dm_template_ui <- renderUI({
    downloadButton("dm_template", tr()("Download CSV template"),
                   class = "btn btn-outline-secondary btn-sm w-100")
  })

  output$cc_template_ui <- renderUI({
    downloadButton("cc_template", tr()("Download CSV template"),
                   class = "btn btn-outline-secondary btn-sm w-100")
  })

  output$td_template_ui <- renderUI({
    downloadButton("td_template", tr()("Download CSV template"),
                   class = "btn btn-outline-secondary btn-sm w-100")
  })

  plot_palette <- reactive({
    if (identical(input$dark_mode_toggle, "dark")) {
      list(background = "#26211c", ink = "#f4f1ea", muted = "#b0a290",
           rule = "#3d362e", branch = "#c2946d", point = "#e5c19d")
    } else {
      list(background = "#f3ede0", ink = "#3d2510", muted = "#6b4c30",
           rule = "#d9c9b0", branch = "#8b5e3c", point = "#5c3d1e")
    }
  })

  template_handler <- function(filename) {
    downloadHandler(
      filename = function() filename,
      content = function(file) {
        write.csv(data.frame(taxon = example_taxa()), file, row.names = FALSE, fileEncoding = "UTF-8")
      }
    )
  }
  output$dm_template <- template_handler("taxodist-taxa-template.csv")
  output$cc_template <- template_handler("taxodist-coverage-template.csv")
  output$td_template <- downloadHandler(
    filename = function() "taxodist-samples-template.csv",
    content = function(file) {
      comm <- distinctness_example()
      write.csv(data.frame(sample = rownames(comm), comm, check.names = FALSE),
                file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  csv_handler <- function(filename, data) {
    downloadHandler(
      filename = function() filename,
      content = function(file) write.csv(data(), file, row.names = FALSE, fileEncoding = "UTF-8")
    )
  }

  matrix_csv <- function(mat, file) {
    write.csv(data.frame(taxon = rownames(mat), mat, check.names = FALSE),
              file, row.names = FALSE, fileEncoding = "UTF-8")
  }

  upload_into <- function(upload_id, textarea_id, limit) {
    observeEvent(input[[upload_id]], {
      req(input[[upload_id]])
      taxa <- tryCatch(
        read_taxa_csv(input[[upload_id]]$datapath),
        error = function(e) {
          showNotification(tr()("Could not read the CSV file: %s", conditionMessage(e)), type = "error")
          character(0)
        }
      )
      if (length(taxa) > limit) {
        showNotification(tr()("The file lists %d taxa; only the first %d were loaded (limit of the web app).",
                              length(taxa), limit), type = "warning", duration = 10)
        taxa <- taxa[seq_len(limit)]
      }
      if (length(taxa) > 0L) {
        updateTextAreaInput(session, textarea_id, value = paste(taxa, collapse = "\n"))
        showNotification(tr()("Loaded %d unique taxa from CSV.", length(taxa)), type = "message")
      }
    })
  }
  upload_into("dm_upload", "dm_taxa", MAX_MATRIX_TAXA)
  upload_into("cc_upload", "cc_taxa", MAX_COVERAGE_TAXA)

  too_many <- function(n, limit) {
    if (n <= limit) return(FALSE)
    showNotification(tr()("This tab is limited to %d taxa in the web app (you entered %d).", limit, n),
                     type = "warning", duration = 8)
    TRUE
  }

  # ── Pairwise Distance ───────────────────────────────────────────────────────

  pd_query <- reactiveVal(NULL)

  run_pairwise <- function(a, b, within = current_within(), source = current_source()) {
    a <- normalize_name(a)
    b <- normalize_name(b)
    if (!nzchar(a) || !nzchar(b)) {
      showNotification(tr()("Enter two taxa."), type = "warning")
      return()
    }
    updateTextInput(session, "pd_taxon_a", value = a)
    updateTextInput(session, "pd_taxon_b", value = b)
    pd_query(list(a = a, b = b, within = within, source = source, run = Sys.time()))
  }

  observeEvent(input$pd_run, run_pairwise(input$pd_taxon_a, input$pd_taxon_b))
  observeEvent(input$example_pair, {
    nav_select("main_tabs", "pairwise")
    run_pairwise(input$example_pair$a, input$example_pair$b)
  })
  observeEvent(input$pd_example, {
    pair <- sample(shuffle_pool, 2)
    updateTextInput(session, "pd_taxon_a", value = pair[1])
    updateTextInput(session, "pd_taxon_b", value = pair[2])
  })

  pd_resolved <- reactive({
    query <- pd_query()
    req(query)
    with_loading(run_query(resolve(c(query$a, query$b), query$within, query$source)))
  })

  pd_result <- reactive({
    resolved <- pd_resolved()
    query <- isolate(pd_query())
    if (!is.null(resolved$error)) return(list(error = resolved$error))
    res <- resolved$value
    if (!all(is_found(res$status))) return(list(res = res, within = query$within, missing = TRUE))
    m <- metric()
    computed <- run_query(distance_matrix(res, progress = FALSE, metric = m))
    if (!is.null(computed$error)) return(list(error = computed$error, res = res))
    lin_a <- res$lineage[[1]]
    lin_b <- res$lineage[[2]]
    h <- common_prefix_depth(lin_a, lin_b)
    list(
      res = res, within = query$within, missing = FALSE, metric = m,
      distance = as.matrix(computed$value)[1, 2],
      mrca_depth = h, mrca = if (h > 0L) lin_a[[h]] else NA_character_,
      depth_a = length(lin_a), depth_b = length(lin_b)
    )
  })

  ambiguity_notes <- function(res) {
    rows <- which(res$status == "ambiguous")
    if (length(rows) == 0L) return(NULL)
    lapply(rows, function(i) {
      div(class = "data-quality-notice",
          tr()("“%s” matches %d entries in %s; using %s (ID %s).",
               res$input[[i]], res$n_candidates[[i]], source_name(resolution_source(res)),
               res$resolved_name[[i]], res$id[[i]]),
          div(class = "mt-2", candidate_select(res$input[[i]], res$candidates[[i]], res$id[[i]])))
    })
  }

  distance_explanation <- function(r) {
    d <- r$distance
    h <- r$mrca_depth
    if (is.na(d)) return(tr()("The distance could not be computed."))
    if (is.infinite(d) || h == 0L) return(tr()("No common ancestor found."))
    if (d == 0) return(tr()("The two inputs resolve to the same hierarchy node."))
    switch(r$metric,
           reciprocal = tr()("MRCA at depth %d; distance = 1 / %d.", h, h),
           path = tr()("MRCA at depth %d; distance = %d + %d − 2 × %d = %s edges.",
                       h, r$depth_a, r$depth_b, h, format_distance(d)),
           wu_palmer = tr()("MRCA at depth %d; distance = 1 − 2 × %d / (%d + %d).",
                            h, h, r$depth_a, r$depth_b),
           ranked = tr()("MRCA at depth %d; distance counted in steps between the standard ranks (kingdom … species) of the two lineages.", h))
  }

  output$pd_result_ui <- renderUI({
    if (is.null(pd_query())) return(placeholder(tr()("Enter two taxon names (or identifiers) and click Compute Distance, or try one of the example pairs.")))
    r <- pd_result()
    if (!is.null(r$error)) return(error_notice(r$error))
    if (isTRUE(r$missing)) {
      return(tagList(resolution_notice(r$res), ambiguity_notes(r$res)))
    }
    res <- r$res
    d <- r$distance
    dist_fmt <- if (is.infinite(d)) "∞" else if (d == 0) tr()("0 (identical)") else format_distance(d)

    tagList(
      div(class = "result-box mb-3",
          fluidRow(
            column(4,
                   div(class = "result-label", tr()("Distance"),
                       span(class = "metric-chip", metric_name(r$metric))),
                   div(class = "result-distance", dist_fmt)
            ),
            column(8,
                   div(class = "result-label", tr()("Most Recent Common Ancestor")),
                   div(class = "result-mrca", if (is.na(r$mrca)) "—" else
                     sci(r$mrca, if (r$mrca_depth > 0L && "ranks" %in% names(res) &&
                                     length(res$ranks[[1]]) >= r$mrca_depth) res$ranks[[1]][[r$mrca_depth]] else NA)),
                   div(class = "result-meta mt-1",
                       tr()("MRCA depth: %d | Depth %s: %d | Depth %s: %d",
                            r$mrca_depth, res$input[[1]], r$depth_a, res$input[[2]], r$depth_b)
                   ),
                   div(class = "result-meta mt-1 fst-italic", distance_explanation(r)),
                   if (nzchar(r$within)) div(class = "result-meta mt-1",
                                             icon("filter"), " ", tr()("Names restricted to %s.", r$within)),
                   div(class = "result-actions", share_button("pd_share"))
            )
          )
      ),
      taxon_images(res),
      ambiguity_notes(res)
    )
  })

  observeEvent(input$pd_share, {
    r <- pd_result()
    req(r$res)
    show_share_modal(list(tab = "pairwise", a = r$res$input[[1]], b = r$res$input[[2]]), r$within,
                     resolution_source(r$res))
  })

  output$pd_lineage_ui <- renderUI({
    if (is.null(pd_query())) return(NULL)
    r <- pd_result()
    if (!is.null(r$error) || isTRUE(r$missing) || is.null(r$res)) return(NULL)
    res <- r$res
    h <- r$mrca_depth

    render_lineage <- function(i) {
      lin <- res$lineage[[i]]
      classes <- rep("lineage-node", length(lin))
      if (h > 0L) {
        classes[seq_len(h)] <- "lineage-node shared"
        classes[h] <- "lineage-node mrca"
      }
      tagList(
        div(class = "result-label mb-1", sci(res$input[[i]], terminal_rank(res, i)),
            if (!is.na(res$id[[i]])) span(class = "metric-chip", paste("ID", res$id[[i]]))),
        div(style = "line-height: 2.2;",
            lineage_nodes(lin, classes, ranks = res$ranks[[i]], terminal_id = res$id[[i]],
                          source = resolution_source(res)))
      )
    }

    card(
      card_header(tr()("Lineage Comparison")),
      div(class = "p-3",
          div(class = "mb-2",
              span(class = "lineage-node shared", "■"), tr()(" Shared trunk  "),
              span(class = "lineage-node mrca", "■"), tr()(" MRCA  "),
              span(class = "lineage-node", "■"), tr()(" Unique"),
              span(class = "rank-badge rank-standard ms-3", tr()("Rank")),
              span(class = "result-meta", tr()("standard ranks are highlighted"))
          ),
          source_note(res),
          if (h == 0L) div(class = "data-quality-notice", tr()("These lineages share no node, so they have no common ancestor.")),
          fluidRow(
            column(6, render_lineage(1)),
            column(6, render_lineage(2))
          )
      )
    )
  })

  # ── Distance Matrix ─────────────────────────────────────────────────────────

  dm_query <- reactiveVal(NULL)

  observeEvent(input$dm_example, {
    taxa <- sample(shuffle_pool, sample(5:7, 1))
    updateTextAreaInput(session, "dm_taxa", value = paste(taxa, collapse = "\n"))
  })

  observeEvent(input$dm_run, {
    taxa <- parse_taxa_input(input$dm_taxa)
    if (length(taxa) < 2L) {
      showNotification(tr()("Enter at least two taxa."), type = "warning")
      return()
    }
    if (too_many(length(taxa), MAX_MATRIX_TAXA)) return()
    dm_query(list(taxa = taxa, within = current_within(), source = current_source(), run = Sys.time()))
  })

  # Names are resolved once; the matrix, the tree and the bundle all reuse
  # this resolution, so changing the metric needs no network request.
  dm_resolved <- reactive({
    query <- dm_query()
    req(query)
    with_loading(run_query(resolve(query$taxa, query$within, query$source)))
  })

  dm_tree <- reactive({
    resolved <- dm_resolved()
    res <- resolved$value
    if (is.null(res)) return(list(tree = NULL, error = NULL))
    found <- is_found(res$status)
    if (sum(found) < 2L) return(list(tree = NULL, error = tr()("At least two resolved taxa are required to build a tree.")))
    built <- run_query(taxo_tree(res[found, ], progress = FALSE))
    list(tree = built$value, error = built$error)
  })

  dm_result <- reactive({
    resolved <- dm_resolved()
    query <- isolate(dm_query())
    if (!is.null(resolved$error)) return(list(error = resolved$error))
    res <- resolved$value
    m <- metric()
    computed <- run_query(distance_matrix(res, progress = FALSE, metric = m))
    if (!is.null(computed$error)) return(list(error = computed$error, res = res, within = query$within))
    matrix <- computed$value
    found <- is_found(res$status)
    complete <- all(found) && all(is.finite(matrix))
    list(res = res, taxa = res$input, matrix = matrix, metric = m, within = query$within,
         complete = complete, missing = res$input[!found])
  })

  output$dm_result_ui <- renderUI({
    if (is.null(dm_query())) return(placeholder(tr()("Enter at least two taxa, one per line, and click Build Matrix. Shuffle fills in an example list.")))
    r <- dm_result()
    if (!is.null(r$error)) {
      return(tagList(if (!is.null(r$res)) audit_ui(r$res, within = r$within %or% ""), error_notice(r$error)))
    }
    tree <- dm_tree()
    ht <- max(350, length(r$taxa) * 30)

    tagList(
      resolution_notice(r$res),
      audit_ui(r$res, within = r$within),
      if (!r$complete && length(r$missing) == 0L) div(
        class = "data-quality-notice",
        tr()("Some distances are infinite (no common ancestor). The table is available, but the ordination requires a complete finite matrix.")
      ),
      card(
        card_header(tr()("Distance Matrix"), span(class = "metric-chip", metric_name(r$metric))),
        div(class = "p-2", DTOutput("dm_table")),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("dm_download_csv", tr()("Matrix (CSV)"), class = "btn btn-outline-secondary btn-sm"),
            if (!is.null(tree$tree)) downloadButton("dm_download_newick", tr()("Tree (Newick)"), class = "btn btn-outline-secondary btn-sm"),
            downloadButton("dm_download_bundle", tr()("Analysis bundle (JSON)"), class = "btn btn-outline-secondary btn-sm"),
            share_button("dm_share")
        )
      ),
      fluidRow(
        class = "mt-3",
        column(6,
               card(
                 card_header(tr()("Classification tree")),
                 div(class = "p-2", plotOutput("dm_tree", height = paste0(ht, "px"))),
                 div(class = "px-3 pb-2 result-meta fst-italic",
                     tr()("The tree shows the classification itself; branch heights use the reciprocal metric (1 / MRCA depth).")),
                 if (!is.null(tree$tree)) div(class = "px-3 pb-3",
                     downloadButton("dm_download_tree_png", tr()("Download PNG"), class = "btn btn-outline-secondary btn-sm"))
               )
        ),
        column(6,
               card(
                 card_header(tr()("Ordination (PCoA)")),
                 div(class = "p-2", plotOutput("dm_pcoa", height = paste0(ht, "px"))),
                 if (r$complete) div(class = "px-3 pb-3",
                     downloadButton("dm_download_pcoa_png", tr()("Download PNG"), class = "btn btn-outline-secondary btn-sm"))
               )
        )
      )
    )
  })

  observeEvent(input$dm_share, {
    r <- dm_result()
    req(r$taxa)
    show_share_modal(list(tab = "matrix", taxa = paste(r$taxa, collapse = ",")), r$within,
                     resolution_source(r$res))
  })

  output$dm_table <- renderDT({
    r <- dm_result()
    req(r$matrix)
    matrix_dt(as.matrix(r$matrix))
  })

  tree_plot <- function(tree, pal, italic = logical(0)) {
    layout <- tree_layout(tree)
    tip_face <- ifelse(is.na(italic[layout$tips$label]), name_is_italic(layout$tips$label),
                       italic[layout$tips$label])
    layout$tips$face <- ifelse(tip_face, "italic", "plain")
    n <- nrow(layout$tips)
    max_x <- if (layout$max_x > 0) layout$max_x else 1
    label_space <- max(nchar(layout$tips$label)) * max_x * 0.022
    nodes <- layout$nodes[nzchar(layout$nodes$label), , drop = FALSE]
    if (n > NODE_LABEL_LIMIT) nodes <- nodes[0, , drop = FALSE]

    ggplot() +
      geom_segment(data = layout$segments, aes(x = x, xend = xend, y = y, yend = yend),
                   colour = pal$point, linewidth = 1) +
      geom_text(data = layout$tips, aes(x = x, y = y, label = label, fontface = face),
                hjust = 0, nudge_x = -max_x * 0.015, size = max(3, 5 - n * 0.05),
                family = "sans", colour = pal$ink) +
      geom_point(data = nodes, aes(x = x, y = y),
                 colour = pal$branch, fill = pal$background, shape = 21, size = 3, stroke = 1.1) +
      geom_text(data = nodes, aes(x = x, y = y, label = label),
                vjust = -0.8, size = 3.6, family = "sans", colour = pal$branch) +
      scale_x_reverse(limits = c(max_x * 1.05, -label_space)) +
      scale_y_continuous(expand = expansion(mult = 0.06)) +
      labs(x = tr()("Taxonomic hierarchy distance"), y = NULL) +
      theme_minimal(base_family = "sans") +
      theme(
        axis.text.x      = element_text(color = pal$muted, size = 8),
        axis.text.y      = element_blank(),
        axis.title.x     = element_text(color = pal$muted, size = 9),
        panel.grid       = element_blank(),
        plot.background  = element_rect(fill = pal$background, colour = NA),
        panel.background = element_rect(fill = pal$background, colour = NA),
        plot.margin      = margin(10, 10, 10, 10)
      )
  }

  pcoa_plot <- function(matrix, pal, italic = logical(0)) {
    ord <- quietly(taxo_ordinate(matrix, k = 2))
    validate(need(!is.null(ord$points), tr()("Ordination requires a complete matrix with finite distances.")))
    df <- as.data.frame(ord$points)
    if (ncol(df) == 1L) df$V2 <- 0
    colnames(df) <- c("PC1", "PC2")
    df$Taxon <- rownames(df)
    df$face <- ifelse(ifelse(is.na(italic[df$Taxon]), name_is_italic(df$Taxon), italic[df$Taxon]),
                      "italic", "plain")

    gof_pct <- round(ord$GOF[1] * 100, 1)
    pcoa_subtitle <- tr()("Goodness-of-fit: %s%%", gof_pct)
    if (is.finite(gof_pct) && gof_pct < 50) {
      pcoa_subtitle <- paste(pcoa_subtitle, tr()("Limited two-dimensional representation."), sep = " — ")
    }
    eig_pos <- ord$eig[ord$eig > 0]
    var_pct <- 100 * eig_pos / sum(eig_pos)
    pc1_label <- tr()("Coordinate 1")
    pc2_label <- tr()("Coordinate 2")
    if (length(var_pct) >= 2L) {
      pc1_label <- sprintf("%s (%.1f%%)", pc1_label, var_pct[1])
      pc2_label <- sprintf("%s (%.1f%%)", pc2_label, var_pct[2])
    }

    ggplot(df, aes(x = PC1, y = PC2, label = Taxon, fontface = face)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = pal$rule, linewidth = 0.5) +
      geom_vline(xintercept = 0, linetype = "dashed", color = pal$rule, linewidth = 0.5) +
      geom_point(color = pal$branch, fill = pal$background, shape = 21, size = 3.5, stroke = 1.4) +
      geom_text_repel(family = "sans", color = pal$ink, size = 4.2,
                      box.padding = 0.5, point.padding = 0.3,
                      segment.color = pal$rule, segment.alpha = 0.6) +
      labs(x = pc1_label, y = pc2_label, subtitle = pcoa_subtitle) +
      theme_minimal(base_family = "sans") +
      theme(
        text = element_text(color = pal$ink),
        axis.text = element_text(color = pal$muted),
        panel.grid.major = element_line(color = pal$rule),
        panel.grid.minor = element_blank(),
        plot.background  = element_rect(fill = pal$background, colour = NA),
        panel.background = element_rect(fill = pal$background, colour = NA),
        plot.margin      = margin(10, 20, 10, 10),
        plot.subtitle    = element_text(color = pal$muted, face = "italic")
      )
  }

  output$dm_tree <- renderPlot({
    r <- dm_result()
    req(r$res)
    tree <- dm_tree()
    validate(need(is.null(tree$error),
                  paste(tr()("The classification tree could not be built:"), clean_message(tree$error %or% ""))))
    validate(need(!is.null(tree$tree), tr()("The classification tree could not be built.")))
    tree_plot(tree$tree, plot_palette(), italic_lookup(r$res))
  }, bg = "transparent")

  output$dm_pcoa <- renderPlot({
    r <- dm_result()
    req(r$matrix)
    validate(need(r$complete, tr()("Ordination requires a complete matrix with finite distances.")))
    pcoa_plot(r$matrix, plot_palette(), italic_lookup(r$res))
  }, bg = "transparent")

  png_handler <- function(filename, build, n_taxa) {
    downloadHandler(
      filename = function() filename,
      content = function(file) {
        ggsave(file, plot = build(), width = 9, height = max(5, n_taxa() * 0.3),
               dpi = 200, bg = plot_palette()$background)
      }
    )
  }
  output$dm_download_tree_png <- png_handler("taxodist-tree.png",
                                             function() tree_plot(dm_tree()$tree, plot_palette(), italic_lookup(dm_result()$res)),
                                             function() length(dm_result()$taxa))
  output$dm_download_pcoa_png <- png_handler("taxodist-pcoa.png",
                                             function() pcoa_plot(dm_result()$matrix, plot_palette(), italic_lookup(dm_result()$res)),
                                             function() length(dm_result()$taxa))

  output$dm_download_csv <- downloadHandler(
    filename = function() "taxodist-distance-matrix.csv",
    content = function(file) matrix_csv(as.matrix(dm_result()$matrix), file)
  )

  output$dm_download_newick <- downloadHandler(
    filename = function() "taxodist-tree.nwk",
    content = function(file) writeLines(ape::write.tree(dm_tree()$tree), file)
  )

  # The bundle reuses the resolution of the matrix: no new request, and the
  # candidates chosen in the audit are kept.
  output$dm_download_bundle <- downloadHandler(
    filename = function() "taxodist-analysis.json",
    content = function(file) {
      r <- dm_result()
      bundle <- quietly(taxo_bundle(r$res, progress = FALSE, metric = r$metric))
      write_taxodist_bundle(bundle, file)
    }
  )

  # ── Between Groups ──────────────────────────────────────────────────────────

  bg_query <- reactiveVal(NULL)

  observeEvent(input$bg_example, {
    picked <- sample(shuffle_pool, 7)
    updateTextAreaInput(session, "bg_rows", value = paste(picked[1:3], collapse = "\n"))
    updateTextAreaInput(session, "bg_cols", value = paste(picked[4:7], collapse = "\n"))
  })

  observeEvent(input$bg_run, {
    rows <- parse_taxa_input(input$bg_rows)
    cols <- parse_taxa_input(input$bg_cols)
    if (length(rows) == 0L || length(cols) == 0L) {
      showNotification(tr()("Enter at least one taxon in each group."), type = "warning")
      return()
    }
    if (length(rows) + length(cols) > MAX_GROUP_TAXA) {
      showNotification(tr()("Group comparisons are limited to %d taxa in total in the web app.", MAX_GROUP_TAXA),
                       type = "warning", duration = 8)
      return()
    }
    bg_query(list(rows = rows, cols = cols, within = current_within(), source = current_source(), run = Sys.time()))
  })

  bg_resolved <- reactive({
    query <- bg_query()
    req(query)
    with_loading(run_query(resolve(unique(c(query$rows, query$cols)), query$within, query$source)))
  })

  bg_result <- reactive({
    resolved <- bg_resolved()
    query <- isolate(bg_query())
    if (!is.null(resolved$error)) return(list(error = resolved$error))
    res <- resolved$value
    m <- metric()
    computed <- run_query(cross_distances(res[match(query$rows, res$input), ],
                                          res[match(query$cols, res$input), ],
                                          progress = FALSE, metric = m))
    if (!is.null(computed$error)) return(list(error = computed$error, res = res, within = query$within))
    list(res = res, matrix = computed$value, metric = m, within = query$within)
  })

  output$bg_result_ui <- renderUI({
    if (is.null(bg_query())) return(placeholder(tr()("Enter the taxa of two groups and click Compare Groups. Shuffle fills in an example.")))
    r <- bg_result()
    if (!is.null(r$error)) {
      return(tagList(if (!is.null(r$res)) audit_ui(r$res, within = r$within %or% ""), error_notice(r$error)))
    }
    tagList(
      resolution_notice(r$res),
      audit_ui(r$res, within = r$within),
      card(
        card_header(tr()("Distances between groups"), span(class = "metric-chip", metric_name(r$metric))),
        div(class = "p-2", DTOutput("bg_table")),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("bg_download_csv", tr()("Matrix (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      )
    )
  })

  output$bg_table <- renderDT({
    r <- bg_result()
    req(r$matrix)
    matrix_dt(r$matrix)
  })

  output$bg_download_csv <- downloadHandler(
    filename = function() "taxodist-group-distances.csv",
    content = function(file) matrix_csv(bg_result()$matrix, file)
  )

  # ── Closest Relative ────────────────────────────────────────────────────────

  cr_query <- reactiveVal(NULL)

  observeEvent(input$cr_example, {
    picked <- sample(shuffle_pool, sample(5:6, 1))
    updateTextInput(session, "cr_query", value = picked[1])
    updateTextAreaInput(session, "cr_candidates", value = paste(picked[-1], collapse = "\n"))
  })

  observeEvent(input$cr_run, {
    query <- normalize_name(input$cr_query)
    candidates <- parse_taxa_input(input$cr_candidates)
    if (!nzchar(query) || length(candidates) == 0L) {
      showNotification(tr()("Enter a query taxon and at least one candidate."), type = "warning")
      return()
    }
    if (too_many(length(candidates), MAX_CANDIDATES)) return()
    cr_query(list(query = query, candidates = candidates, within = current_within(), source = current_source(), run = Sys.time()))
  })

  cr_resolved <- reactive({
    query <- cr_query()
    req(query)
    with_loading(run_query(resolve(c(query$query, query$candidates), query$within, query$source)))
  })

  cr_result <- reactive({
    resolved <- cr_resolved()
    query <- isolate(cr_query())
    if (!is.null(resolved$error)) return(list(error = resolved$error))
    res <- resolved$value
    focal <- res[1, ]
    cand <- res[-1, ]
    if (!is_found(focal$status)) return(list(res = res, focal = focal, focal_missing = TRUE, within = query$within))
    m <- metric()
    computed <- run_query(cross_distances(focal, cand, progress = FALSE, metric = m))
    if (!is.null(computed$error)) return(list(error = computed$error, res = res, within = query$within))
    ranking <- data.frame(
      taxon = cand$input,
      distance = as.numeric(computed$value[1, ]),
      depth = cand$lineage_depth,
      status = cand$status,
      id = cand$id,
      stringsAsFactors = FALSE
    )
    ranking <- ranking[order(ranking$distance, na.last = TRUE), , drop = FALSE]
    rownames(ranking) <- NULL
    list(res = res, focal = focal, cand = cand, df = ranking, metric = m, within = query$within)
  })

  output$cr_result_ui <- renderUI({
    if (is.null(cr_query())) return(placeholder(tr()("Enter a query taxon and a list of candidates, then click Find Closest to rank the candidates by distance.")))
    r <- cr_result()
    if (!is.null(r$error)) return(error_notice(r$error))
    if (isTRUE(r$focal_missing)) return(tagList(resolution_notice(r$focal), audit_ui(r$res, within = r$within)))

    df <- r$df
    found <- df[!is.na(df$distance), , drop = FALSE]
    if (nrow(found) == 0L) return(tagList(resolution_notice(r$cand), audit_ui(r$res, within = r$within)))
    closest <- found[1, ]

    finite_distances <- df$distance[is.finite(df$distance)]
    max_dist <- if (length(finite_distances) > 0L) max(finite_distances) else 1
    if (!is.finite(max_dist) || max_dist <= 0) max_dist <- 1

    any_shallow <- any(!is.na(df$depth) & df$depth < SHALLOW_LINEAGE_GUIDE)
    italic <- italic_lookup(r$res)

    rows <- lapply(seq_len(nrow(df)), function(i) {
      row <- df[i, ]
      marker_pct <- if (is.na(row$distance)) 0L else if (is.infinite(row$distance)) 100L else
        round(100 * row$distance / max_dist)
      marker_pct <- min(100L, max(0L, marker_pct))
      is_shallow <- !is.na(row$depth) && row$depth < SHALLOW_LINEAGE_GUIDE
      depth_lbl <- if (is.na(row$depth)) "?" else as.character(row$depth)

      tags$tr(
        class = if (is_shallow) "shallow-lineage-row" else NULL,
        tags$td(style = "padding:0.4rem 0.6rem;",
                if (isTRUE(italic[row$taxon])) tags$em(class = "sci", row$taxon) else row$taxon, tags$span(class = "warning-icon", if (is_shallow) " ⚠" else "")),
        tags$td(style = "padding:0.4rem 0.6rem; font-family:'DM Mono',monospace; font-size:0.82rem;",
                if (is.na(row$distance)) span(class = paste0("status-pill status-", row$status), status_label(row$status))
                else format_distance(row$distance)),
        tags$td(class = "depth-value",
                style = "padding:0.4rem 0.6rem; font-family:'DM Mono',monospace; font-size:0.78rem;",
                depth_lbl),
        tags$td(style = "padding:0.4rem 0.9rem; width:35%;",
                if (!is.na(row$distance)) div(
                  class = "distance-track",
                  title = tr()("Left is closer; right is more distant."),
                  div(class = paste("distance-marker", if (i == 1L) "closest" else "candidate"),
                      style = sprintf("left:%d%%;", marker_pct))
                ))
      )
    })

    tagList(
      div(class = "result-box mb-3",
          div(class = "result-label", tr()("Closest relative to")),
          div(style = "font-weight:600; font-size:1.3rem;", sci(r$focal$input, terminal_rank(r$res, 1L))),
          div(class = "result-meta", tr()("lineage depth: %d", r$focal$lineage_depth)),
          div(class = "result-label mt-2", tr()("is")),
          div(class = "result-mrca", if (isTRUE(italic[closest$taxon])) tags$em(class = "sci", closest$taxon) else closest$taxon),
          div(class = "result-meta",
              tr()("distance = %s", format_distance(closest$distance)),
              span(class = "metric-chip", metric_name(r$metric)),
              if (!is.na(closest$depth)) tr()(" | lineage depth: %d", closest$depth) else "")
      ),
      taxon_images(r$res, c(1L, match(closest$taxon, r$res$input)[1])),
      resolution_notice(r$cand),
      audit_ui(r$res, within = r$within),
      if (any_shallow)
        div(class = "data-quality-notice",
            tags$b(tr()("⚠ Data quality notice: ")),
            tr()("Some taxa have few hierarchy levels in %s, so their distances are coarser.",
                 source_name(resolution_source(r$res)))),
      card(
        card_header(tr()("All candidates ranked")),
        div(class = "p-0", style = "overflow-x:auto;",
            tags$table(
              class = "table table-sm mb-0",
              style = "font-size:0.85rem;",
              tags$thead(tags$tr(
                tags$th(style = "padding:0.4rem 0.6rem;", tr()("Taxon")),
                tags$th(style = "padding:0.4rem 0.6rem;", tr()("Distance")),
                tags$th(style = "padding:0.4rem 0.6rem;", tr()("Depth")),
                tags$th(style = "padding:0.4rem 0.6rem;", tr()("Relative separation"))
              )),
              tags$tbody(rows)
            )
        ),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("cr_download_csv", tr()("Ranking (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      )
    )
  })

  output$cr_download_csv <- csv_handler("taxodist-closest-relatives.csv", function() {
    r <- cr_result()
    data.frame(query = r$focal$input, r$df, metric = r$metric, check.names = FALSE)
  })

  # ── Taxonomic Distinctness ──────────────────────────────────────────────────

  td_community <- reactiveVal(NULL)
  td_query <- reactiveVal(NULL)

  observeEvent(input$td_upload, {
    req(input$td_upload)
    comm <- tryCatch(read_community_csv(input$td_upload$datapath), error = function(e) {
      showNotification(tr()("Could not read the CSV file: %s", conditionMessage(e)), type = "error", duration = 10)
      NULL
    })
    if (is.null(comm)) return()
    if (nrow(comm) == 0L || ncol(comm) < 2L) {
      showNotification(tr()("The table needs at least one sample with two taxa present."), type = "warning")
      return()
    }
    if (nrow(comm) > MAX_DISTINCT_SAMPLES || ncol(comm) > MAX_DISTINCT_TAXA) {
      showNotification(tr()("Tables are limited to %d samples and %d taxa in the web app.",
                            MAX_DISTINCT_SAMPLES, MAX_DISTINCT_TAXA), type = "warning", duration = 10)
      return()
    }
    td_community(comm)
  })
  observeEvent(input$td_clear, td_community(NULL))

  observeEvent(input$td_example, {
    td_community(distinctness_example())
    updateTextAreaInput(session, "td_master", value = paste(distinctness_pool(), collapse = "\n"))
    updateSelectInput(session, "td_metric", selected = "ranked")
  })

  output$td_upload_ui <- renderUI({
    comm <- td_community()
    if (is.null(comm)) return(NULL)
    div(class = "data-quality-notice d-flex align-items-center gap-2",
        div(class = "flex-grow-1",
            tags$b(tr()("Using the samples table:")), " ",
            tr()("%d samples × %d taxa (it replaces the list above).", nrow(comm), ncol(comm))),
        actionButton("td_clear", tr()("Clear"),
                     class = "btn btn-outline-secondary btn-sm"))
  })

  observeEvent(input$td_run, {
    comm <- td_community()
    if (is.null(comm)) {
      taxa <- parse_taxa_input(input$td_taxa)
      if (length(taxa) < 2L) {
        showNotification(tr()("Enter at least two taxa."), type = "warning")
        return()
      }
      comm <- matrix(1, nrow = 1L, ncol = length(taxa), dimnames = list("sample", taxa))
    }
    master <- parse_taxa_input(input$td_master)
    all_taxa <- unique(c(colnames(comm), master))
    if (too_many(length(all_taxa), MAX_DISTINCT_TAXA)) return()
    seed <- suppressWarnings(as.integer(input$td_seed))
    if (length(seed) != 1L || is.na(seed)) seed <- 1L
    iterations <- suppressWarnings(as.integer(input$td_iter))
    if (length(iterations) != 1L || is.na(iterations) || !iterations %in% c(199L, 499L, 999L)) iterations <- 499L
    td_query(list(comm = comm, master = master, taxa = all_taxa, within = current_within(), source = current_source(),
                  n_iter = iterations, seed = seed, run = Sys.time()))
  })

  td_resolved <- reactive({
    query <- td_query()
    req(query)
    with_loading(run_query(resolve(query$taxa, query$within, query$source)))
  })

  td_result <- reactive({
    resolved <- td_resolved()
    query <- isolate(td_query())
    if (!is.null(resolved$error)) return(list(error = resolved$error))
    res <- resolved$value
    m <- input$td_metric
    if (is.null(m) || !m %in% METRICS) m <- "ranked"
    found <- is_found(res$status)
    good <- res$input[found]
    comm <- query$comm
    dropped <- setdiff(colnames(comm), good)
    comm <- comm[, intersect(colnames(comm), good), drop = FALSE]
    if (ncol(comm) < 2L) {
      return(list(res = res, within = query$within,
                  error = tr()("At least two resolved taxa are required in the samples.")))
    }

    with_loading({
      computed <- run_query({
        d_all <- distance_matrix(res[found, ], progress = FALSE, metric = m)
        indices <- taxo_distinctness(comm, d = d_all)
        list(d = d_all, indices = indices)
      })
      if (!is.null(computed$error)) return(list(error = computed$error, res = res, within = query$within))
      d_all <- computed$value$d
      indices <- as.data.frame(computed$value$indices)

      # Master list: the one supplied (plus any sampled taxa missing from it),
      # or the union of the samples when there are several.
      master <- intersect(query$master, good)
      sampled <- colnames(comm)[colSums(comm > 0) > 0]
      added <- if (length(master) > 0L) setdiff(sampled, master) else character(0)
      pool <- if (length(master) > 0L) unique(c(master, sampled)) else if (nrow(comm) > 1L) sampled else character(0)

      test <- NULL
      test_note <- NULL
      if (length(pool) >= 3L) {
        d_pool <- subset_dist(d_all, pool)
        if (any(!is.finite(d_pool))) {
          test_note <- tr()("The test was skipped: some taxa of the master list have no common ancestor (infinite distances).")
        } else {
          tested <- run_query(with_seed(query$seed, {
            per_sample <- lapply(seq_len(nrow(comm)), function(k) {
              present <- colnames(comm)[comm[k, ] > 0]
              if (length(present) < 2L) return(NULL)
              taxo_distinctness_test(present, d_pool, n_iter = query$n_iter)
            })
            sizes <- unique(round(seq(2, length(pool), length.out = min(25L, length(pool) - 1L))))
            limits <- do.call(rbind, lapply(sizes, function(s) {
              t <- taxo_distinctness_test(pool[seq_len(s)], d_pool, n_iter = query$n_iter)
              st <- t$statistics[t$statistics$statistic == "Delta_plus", ]
              data.frame(S = s, lower = st$lower, upper = st$upper)
            }))
            list(per_sample = per_sample, limits = limits,
                 expected = mean(as.numeric(d_pool)), pool_size = length(pool))
          }))
          if (!is.null(tested$error)) test_note <- clean_message(tested$error) else test <- tested$value
        }
      } else {
        test_note <- tr()("Add a master list (or several samples) to test the samples against random draws.")
      }
      list(res = res, within = query$within, metric = m, indices = indices, test = test,
           test_note = test_note, dropped = dropped, added = added, n_iter = query$n_iter,
           seed = query$seed, samples = rownames(comm))
    })
  })

  td_table <- reactive({
    r <- td_result()
    req(r$indices)
    out <- r$indices
    if (!is.null(r$test)) {
      stat <- function(k, name, column) {
        t <- r$test$per_sample[[k]]
        if (is.null(t)) return(NA_real_)
        t$statistics[t$statistics$statistic == name, column]
      }
      k <- seq_len(nrow(out))
      out$Delta_plus_expected <- vapply(k, stat, numeric(1), "Delta_plus", "expected")
      out$Delta_plus_lower <- vapply(k, stat, numeric(1), "Delta_plus", "lower")
      out$Delta_plus_upper <- vapply(k, stat, numeric(1), "Delta_plus", "upper")
      out$Delta_plus_p_lower <- vapply(k, stat, numeric(1), "Delta_plus", "p_lower")
      out$Lambda_plus_lower <- vapply(k, stat, numeric(1), "Lambda_plus", "lower")
      out$Lambda_plus_upper <- vapply(k, stat, numeric(1), "Lambda_plus", "upper")
      out$Lambda_plus_p_upper <- vapply(k, stat, numeric(1), "Lambda_plus", "p_upper")
    }
    out
  })

  output$td_result_ui <- renderUI({
    if (is.null(td_query())) {
      return(placeholder(tr()("Taxonomic distinctness (Warwick & Clarke) summarizes how taxonomically spread the taxa of a sample are. Δ+ (average distinctness) and Λ+ (its variation) do not depend on sample size, so samples can be compared with random draws from a master list. Click Example to try it.")))
    }
    r <- td_result()
    if (!is.null(r$error)) {
      return(tagList(if (!is.null(r$res)) audit_ui(r$res, within = r$within %or% ""), error_notice(r$error)))
    }
    tagList(
      resolution_notice(r$res),
      audit_ui(r$res, within = r$within),
      if (length(r$dropped) > 0L) div(class = "data-quality-notice",
          tr()("Left out of the indices because they could not be resolved: %s.", paste(r$dropped, collapse = ", "))),
      if (length(r$added) > 0L) div(class = "data-quality-notice",
          tr()("Added to the master list because they occur in the samples: %s.", paste(r$added, collapse = ", "))),
      card(
        card_header(tr()("Taxonomic distinctness"), span(class = "metric-chip", metric_name(r$metric))),
        div(class = "p-2", DTOutput("td_table")),
        div(class = "px-3 pb-2 result-meta fst-italic",
            tr()("Δ: taxonomic diversity; Δ*: taxonomic distinctness; Δ+: average taxonomic distinctness; Λ+: variation in taxonomic distinctness; SΔ+: total taxonomic distinctness. With presence/absence data, Δ and Δ* equal Δ+.")),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("td_download_csv", tr()("Indices (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      ),
      card(
        class = "mt-3",
        card_header(tr()("Funnel plot (Δ+ against the number of taxa)")),
        if (is.null(r$test)) div(class = "p-3 text-muted fst-italic", r$test_note %or% "")
        else tagList(
          div(class = "p-2", plotOutput("td_funnel", height = "430px")),
          div(class = "px-3 pb-2 result-meta fst-italic",
              tr()("The band holds 95%% of Δ+ values of %d random draws of each size from the master list of %d taxa (seed %d); the line is the expected Δ+. Samples below the band are less taxonomically distinct than expected.",
                   r$n_iter, r$test$pool_size, r$seed)),
          div(class = "px-3 pb-3 result-actions",
              downloadButton("td_download_png", tr()("Download PNG"), class = "btn btn-outline-secondary btn-sm"))
        )
      )
    )
  })

  output$td_table <- renderDT({
    out <- td_table()
    numeric_columns <- names(out)[vapply(out, is.numeric, logical(1)) & names(out) != "S"]
    labels <- c(sample = tr()("Sample"), S = "S", Delta = "Δ", Delta_star = "Δ*", Delta_plus = "Δ+",
                Lambda_plus = "Λ+", SDelta_plus = "SΔ+",
                Delta_plus_expected = tr()("Δ+ expected"),
                Delta_plus_lower = tr()("Δ+ 2.5%"), Delta_plus_upper = tr()("Δ+ 97.5%"),
                Delta_plus_p_lower = tr()("p (Δ+ lower)"),
                Lambda_plus_lower = tr()("Λ+ 2.5%"), Lambda_plus_upper = tr()("Λ+ 97.5%"),
                Lambda_plus_p_upper = tr()("p (Λ+ higher)"))
    datatable(out, rownames = FALSE, colnames = unname(labels[names(out)]),
              options = list(pageLength = 15, dom = "tip", scrollX = TRUE),
              class = "compact hover", selection = "none") |>
      formatRound(numeric_columns, digits = 4)
  })

  funnel_plot <- function(r, pal) {
    test <- r$test
    points <- data.frame(sample = r$indices$sample, S = r$indices$S, Delta_plus = r$indices$Delta_plus)
    inside <- vapply(seq_len(nrow(points)), function(k) {
      t <- test$per_sample[[k]]
      if (is.null(t) || is.na(points$Delta_plus[k])) return(NA)
      st <- t$statistics[t$statistics$statistic == "Delta_plus", ]
      points$Delta_plus[k] >= st$lower && points$Delta_plus[k] <= st$upper
    }, logical(1))
    points$position <- ifelse(is.na(inside), "na", ifelse(inside, "inside", "outside"))
    points <- points[!is.na(points$Delta_plus), , drop = FALSE]
    limits <- test$limits

    ggplot() +
      geom_ribbon(data = limits, aes(x = S, ymin = lower, ymax = upper), fill = pal$rule, alpha = 0.55) +
      geom_line(data = limits, aes(x = S, y = lower), colour = pal$branch, linetype = "dashed") +
      geom_line(data = limits, aes(x = S, y = upper), colour = pal$branch, linetype = "dashed") +
      geom_hline(yintercept = test$expected, colour = pal$point, linewidth = 0.8) +
      geom_point(data = points, aes(x = S, y = Delta_plus, fill = position),
                 shape = 21, size = 3.6, stroke = 1.2, colour = pal$point) +
      geom_text_repel(data = points, aes(x = S, y = Delta_plus, label = sample),
                      family = "sans", color = pal$ink, size = 4, segment.color = pal$rule) +
      scale_fill_manual(values = c(inside = pal$background, outside = pal$point, na = pal$rule),
                        breaks = c("inside", "outside"),
                        labels = c(tr()("inside the 95% band"), tr()("outside the 95% band")),
                        name = NULL, drop = FALSE) +
      labs(x = tr()("Number of taxa (S)"), y = tr()("Average taxonomic distinctness (Δ+)"),
           subtitle = metric_name(r$metric)) +
      theme_minimal(base_family = "sans") +
      theme(
        text = element_text(color = pal$ink),
        axis.text = element_text(color = pal$muted),
        panel.grid.major = element_line(color = pal$rule),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.background  = element_rect(fill = pal$background, colour = NA),
        panel.background = element_rect(fill = pal$background, colour = NA),
        plot.subtitle    = element_text(color = pal$muted, face = "italic")
      )
  }

  output$td_funnel <- renderPlot({
    r <- td_result()
    req(r$test)
    funnel_plot(r, plot_palette())
  }, bg = "transparent")

  output$td_download_png <- downloadHandler(
    filename = function() "taxodist-distinctness-funnel.png",
    content = function(file) {
      ggsave(file, plot = funnel_plot(td_result(), plot_palette()), width = 9, height = 6,
             dpi = 200, bg = plot_palette()$background)
    }
  )

  output$td_download_csv <- csv_handler("taxodist-distinctness.csv", function() {
    r <- td_result()
    data.frame(td_table(), metric = r$metric, check.names = FALSE)
  })

  # ── Community analyses ──────────────────────────────────────────────────────

  # The table in use: list(comm, origin = "upload" | "example").
  ca_data <- reactiveVal(NULL)
  ca_query <- reactiveVal(NULL)

  check_community <- function(comm) {
    if (is.null(comm)) return(NULL)
    if (nrow(comm) < 2L || ncol(comm) < 2L) {
      showNotification(tr()("The table needs at least two samples and two taxa."), type = "warning")
      return(NULL)
    }
    if (nrow(comm) > MAX_COMMUNITY_SAMPLES || ncol(comm) > MAX_COMMUNITY_TAXA) {
      showNotification(tr()("Tables are limited to %d samples and %d taxa in the web app.",
                            MAX_COMMUNITY_SAMPLES, MAX_COMMUNITY_TAXA), type = "warning", duration = 10)
      return(NULL)
    }
    comm
  }

  observeEvent(input$ca_upload, {
    req(input$ca_upload)
    comm <- tryCatch(read_community_csv(input$ca_upload$datapath), error = function(e) {
      showNotification(tr()("Could not read the CSV file: %s", conditionMessage(e)), type = "error", duration = 10)
      NULL
    })
    comm <- check_community(comm)
    if (!is.null(comm)) ca_data(list(comm = comm, origin = "upload"))
  })
  observeEvent(input$ca_clear, ca_data(NULL))
  observeEvent(input$ca_example, {
    ca_data(list(comm = community_example(), origin = "example"))
    updateTextAreaInput(session, "ca_pool", value = "")
  })

  output$ca_data_ui <- renderUI({
    data <- ca_data()
    if (is.null(data)) return(NULL)
    comm <- data$comm
    div(class = "data-quality-notice",
        div(class = "d-flex align-items-center gap-2",
            div(class = "flex-grow-1",
                tags$b(if (identical(data$origin, "example")) tr()("Using the example table:")
                       else tr()("Using the samples table:")), " ",
                tr()("%d samples × %d taxa (it replaces the pasted table).", nrow(comm), ncol(comm))),
            actionButton("ca_clear", tr()("Clear"),
                         class = "btn btn-outline-secondary btn-sm")),
        if (identical(data$origin, "example"))
          checkboxInput("ca_reference",
                        tr()("Use the precomputed reference distances (taxobase: The Taxonomicon, reciprocal metric; works offline)"),
                        value = isolate(input$ca_reference) %or% TRUE))
  })

  output$ca_template_ui <- renderUI({
    downloadButton("ca_template", tr()("Download CSV template"),
                   class = "btn btn-outline-secondary btn-sm w-100")
  })
  output$ca_template <- downloadHandler(
    filename = function() "taxodist-community-template.csv",
    content = function(file) {
      comm <- community_example()
      write.csv(data.frame(sample = rownames(comm), comm, check.names = FALSE),
                file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  observeEvent(input$ca_run, {
    data <- ca_data()
    if (is.null(data)) {
      text <- input$ca_text %or% ""
      if (!nzchar(trimws(text))) {
        showNotification(tr()("Upload, paste or load a community table first."), type = "warning")
        return()
      }
      comm <- tryCatch(read_community_text(text), error = function(e) {
        showNotification(tr()("Could not read the table: %s", conditionMessage(e)), type = "error", duration = 10)
        NULL
      })
      comm <- check_community(comm)
      if (is.null(comm)) return()
      data <- list(comm = comm, origin = "text")
    }
    pool <- parse_taxa_input(input$ca_pool)
    all_taxa <- unique(c(colnames(data$comm), pool))
    if (too_many(length(all_taxa), MAX_COMMUNITY_TAXA)) return()
    seed <- suppressWarnings(as.integer(input$ca_seed))
    if (length(seed) != 1L || is.na(seed)) seed <- 1L
    iterations <- suppressWarnings(as.integer(input$ca_iter))
    if (length(iterations) != 1L || is.na(iterations) || !iterations %in% SES_ITERATIONS) iterations <- 499L
    pick <- function(value, choices, default) if (length(value) == 1L && value %in% choices) value else default
    null_model <- pick(input$ca_null, c("pool", "independent_swap"), "pool")
    if (identical(null_model, "independent_swap") && iterations > SWAP_MAX_ITER) {
      iterations <- SWAP_MAX_ITER
      showNotification(tr()("The independent swap is limited to %d random communities in the web app.", SWAP_MAX_ITER),
                       type = "warning", duration = 8)
    }
    ca_query(list(
      comm = data$comm, pool = pool, taxa = all_taxa,
      reference = identical(data$origin, "example") && !isFALSE(input$ca_reference),
      within = current_within(), source = current_source(), metric = metric(),
      index = pick(input$ca_index, c("gamma_plus", "theta_plus"), "gamma_plus"),
      ses_index = pick(input$ca_ses_index, c("mpd", "mntd"), "mpd"),
      null_model = null_model,
      weighted = isTRUE(input$ca_weighted),
      n_iter = iterations, seed = seed, run = Sys.time()
    ))
  })

  ca_resolved <- reactive({
    query <- ca_query()
    req(query)
    if (query$reference) return(NULL)
    with_loading(run_query(resolve(query$taxa, query$within, query$source)))
  })

  ca_result <- reactive({
    query <- ca_query()
    req(query)
    resolved <- ca_resolved()
    res <- NULL
    if (query$reference) {
      d_all <- community_example_distances()
      m <- attr(d_all, "method", exact = TRUE) %or% "reciprocal"
      available <- attr(d_all, "Labels", exact = TRUE)
    } else {
      if (!is.null(resolved$error)) return(list(error = resolved$error))
      res <- resolved$value
      found <- is_found(res$status)
      available <- res$input[found]
      m <- query$metric
      if (sum(found) >= 2L) {
        computed <- run_query(distance_matrix(res[found, ], progress = FALSE, metric = m))
        if (!is.null(computed$error)) return(list(error = computed$error, res = res, within = query$within))
        d_all <- computed$value
      }
    }
    comm <- query$comm
    dropped <- setdiff(colnames(comm), available)
    comm <- comm[, intersect(colnames(comm), available), drop = FALSE]
    empty <- rownames(comm)[rowSums(comm > 0) == 0]
    comm <- comm[rowSums(comm > 0) > 0, , drop = FALSE]
    base <- list(res = res, within = query$within, metric = m, query = query,
                 dropped = dropped, empty = empty)
    if (ncol(comm) < 2L || nrow(comm) < 2L) {
      return(c(base, list(error = tr()("At least two samples with two resolved taxa are required."))))
    }
    labels <- attr(d_all, "Labels", exact = TRUE)
    pool <- if (length(query$pool) > 0L) union(intersect(query$pool, labels), colnames(comm)) else labels
    swaps <- as.integer(min(SWAP_MAX, max(SWAP_MIN, 2L * sum(comm > 0))))

    with_loading({
      diss <- run_query(taxo_dissimilarity(comm, d_all, index = query$index, progress = FALSE))
      ses <- run_query(with_seed(query$seed, taxo_ses(
        comm, d_all, index = query$ses_index, null_model = query$null_model, pool = pool,
        n_iter = query$n_iter, abundance_weighted = query$weighted, swaps = swaps, progress = FALSE
      )))
    })
    c(base, list(comm = comm, pool_size = length(pool), swaps = swaps,
                 diss = diss$value, diss_error = diss$error,
                 ses = ses$value, ses_error = ses$error))
  })

  ca_index_label <- function(index) if (identical(index, "theta_plus")) "Θ+" else "Γ+"

  ca_ses_table <- reactive({
    r <- ca_result()
    req(r$ses)
    out <- as.data.frame(unclass(r$ses), stringsAsFactors = FALSE)
    out$null_model <- r$query$null_model
    out$abundance_weighted <- r$query$weighted
    out$metric <- r$metric
    out$seed <- r$query$seed
    out
  })

  output$ca_result_ui <- renderUI({
    if (is.null(ca_query())) {
      return(placeholder(tr()("Compare samples with the taxonomic dissimilarities Γ+ and Θ+ (Clarke, Somerfield & Chapman 2006), which credit closely related taxa as near matches, and test whether the taxa of each sample are more closely related than expected (NRI and NTI of Webb et al. 2002). Click Example to try it.")))
    }
    r <- ca_result()
    q <- r$query
    distance_info <- if (isTRUE(q$reference)) {
      div(class = "source-note", icon("book"), " ",
          tr()("Distances: precomputed reference matrix of the taxobase data set (The Taxonomicon, reciprocal metric); no request is needed."))
    } else if (!is.null(r$res)) {
      tagList(resolution_notice(r$res), audit_ui(r$res, within = r$within %or% ""))
    }
    notices <- tagList(
      if (length(r$dropped) > 0L) div(class = "data-quality-notice",
          tr()("Left out of the indices because they could not be resolved: %s.", paste(r$dropped, collapse = ", "))),
      if (length(r$empty) > 0L) div(class = "data-quality-notice",
          tr()("Samples without any resolved taxon were left out: %s.", paste(r$empty, collapse = ", ")))
    )
    if (!is.null(r$error)) return(tagList(distance_info, notices, error_notice(r$error)))
    n <- nrow(r$comm)
    tagList(
      distance_info,
      notices,
      card(
        card_header(tr()("Taxonomic dissimilarity between samples"),
                    span(class = "metric-chip", ca_index_label(q$index)),
                    span(class = "metric-chip", metric_name(r$metric))),
        if (!is.null(r$diss_error)) error_notice(r$diss_error)
        else tagList(
          div(class = "p-2", DTOutput("ca_diss_table")),
          div(class = "p-2", plotOutput("ca_heatmap", height = paste0(max(320, n * 38 + 120), "px"))),
          div(class = "px-3 pb-2 result-meta fst-italic",
              tr()("Γ+ is the mean distance from every taxon to its nearest relative in the other sample; Θ+ averages this distance within each sample. Samples without any taxon in common are still similar when their taxa are closely related. NA: a sample pair with infinite distances (no common ancestor).")),
          div(class = "px-3 pb-3 result-actions",
              downloadButton("ca_download_diss", tr()("Dissimilarities (CSV)"), class = "btn btn-outline-secondary btn-sm"),
              downloadButton("ca_download_heatmap", tr()("Download PNG"), class = "btn btn-outline-secondary btn-sm"))
        )
      ),
      card(
        class = "mt-3",
        card_header(tr()("Standardized effect sizes"),
                    span(class = "metric-chip", if (identical(q$ses_index, "mntd")) "NTI (MNTD)" else "NRI (MPD)")),
        if (!is.null(r$ses_error)) error_notice(r$ses_error)
        else tagList(
          div(class = "p-2", DTOutput("ca_ses_table")),
          div(class = "px-3 pb-2 result-meta fst-italic",
              tr()("Positive values: the taxa of the sample are more closely related than expected under the null model (clustering); negative values: overdispersion. %d random communities, null model “%s”, pool of %d taxa, seed %d.",
                   q$n_iter,
                   if (identical(q$null_model, "pool")) tr()("Species pool") else tr()("Independent swap"),
                   r$pool_size, q$seed),
              if (identical(q$null_model, "independent_swap")) paste0(" ", tr()("Each random community results from %d swaps.", r$swaps)),
              if (isTRUE(q$weighted)) paste0(" ", tr()("Weighted by abundance."))),
          div(class = "px-3 pb-3 result-actions",
              downloadButton("ca_download_ses", tr()("Effect sizes (CSV)"), class = "btn btn-outline-secondary btn-sm"))
        )
      )
    )
  })

  output$ca_diss_table <- renderDT({
    r <- ca_result()
    req(r$diss)
    matrix_dt(as.matrix(r$diss))
  })

  output$ca_ses_table <- renderDT({
    out <- ca_ses_table()
    shown <- out[, setdiff(names(out), c("null_model", "abundance_weighted", "metric", "seed")), drop = FALSE]
    numeric_columns <- names(shown)[vapply(shown, is.numeric, logical(1)) & !names(shown) %in% c("S", "n_iter")]
    labels <- c(sample = tr()("Sample"), S = "S", observed = tr()("Observed"),
                null_mean = tr()("Null mean"), null_sd = tr()("Null SD"), z = "z",
                NRI = "NRI", NTI = "NTI", p_lower = tr()("p (lower)"), p_upper = tr()("p (higher)"),
                n_iter = tr()("Random communities"))
    datatable(shown, rownames = FALSE, colnames = unname(labels[names(shown)]),
              options = list(pageLength = 15, dom = "tip", scrollX = TRUE),
              class = "compact hover", selection = "none") |>
      formatRound(numeric_columns, digits = 4)
  })

  # Heatmap of the dissimilarities (one hue, light to dark), samples ordered
  # by average-linkage clustering when every value is finite.
  dissimilarity_heatmap <- function(r, pal) {
    mat <- as.matrix(r$diss)
    order <- rownames(mat)
    if (nrow(mat) > 2L && all(is.finite(r$diss))) {
      order <- order[stats::hclust(r$diss, method = "average")$order]
    }
    df <- expand.grid(a = order, b = order, stringsAsFactors = FALSE)
    df$value <- mat[cbind(match(df$a, rownames(mat)), match(df$b, colnames(mat)))]
    df$a <- factor(df$a, levels = order)
    df$b <- factor(df$b, levels = rev(order))
    p <- ggplot(df, aes(x = a, y = b, fill = value)) +
      geom_tile(colour = pal$background, linewidth = 1) +
      scale_fill_gradient(low = pal$background, high = pal$branch, na.value = pal$rule,
                          name = ca_index_label(r$query$index)) +
      labs(x = NULL, y = NULL, subtitle = metric_name(r$metric)) +
      coord_equal() +
      theme_minimal(base_family = "sans") +
      theme(
        text = element_text(color = pal$ink),
        axis.text = element_text(color = pal$muted),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        plot.background  = element_rect(fill = pal$background, colour = NA),
        panel.background = element_rect(fill = pal$background, colour = NA),
        plot.subtitle    = element_text(color = pal$muted, face = "italic")
      )
    if (nrow(mat) <= 12L) {
      p <- p + geom_text(aes(label = format_distance(value, 3)), colour = pal$ink, size = 3.2, family = "sans")
    }
    p
  }

  output$ca_heatmap <- renderPlot({
    r <- ca_result()
    req(r$diss)
    dissimilarity_heatmap(r, plot_palette())
  }, bg = "transparent")

  output$ca_download_heatmap <- downloadHandler(
    filename = function() "taxodist-dissimilarity-heatmap.png",
    content = function(file) {
      r <- ca_result()
      size <- max(5, nrow(as.matrix(r$diss)) * 0.4 + 2)
      ggsave(file, plot = dissimilarity_heatmap(r, plot_palette()), width = size + 1.5, height = size,
             dpi = 200, bg = plot_palette()$background)
    }
  )

  output$ca_download_diss <- downloadHandler(
    filename = function() paste0("taxodist-", ca_result()$query$index, ".csv"),
    content = function(file) {
      r <- ca_result()
      mat <- as.matrix(r$diss)
      write.csv(data.frame(sample = rownames(mat), mat, check.names = FALSE,
                           index = r$query$index, metric = r$metric),
                file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  output$ca_download_ses <- csv_handler("taxodist-effect-sizes.csv", function() ca_ses_table())

  # ── Compare sources ─────────────────────────────────────────────────────────

  cs_query <- reactiveVal(NULL)

  observeEvent(input$cs_example, {
    updateTextAreaInput(session, "cs_taxa", value = paste(compare_example_taxa(), collapse = "\n"))
  })

  observeEvent(input$cs_run, {
    taxa <- parse_taxa_input(input$cs_taxa)
    ids <- taxa[is_any_source_id(taxa)]
    if (length(ids) > 0L) {
      showNotification(tr()("Identifiers are specific to one source; enter names instead of: %s",
                            paste(ids, collapse = ", ")), type = "warning", duration = 8)
      return()
    }
    if (length(taxa) < 3L) {
      showNotification(tr()("Enter at least three taxa."), type = "warning")
      return()
    }
    if (too_many(length(taxa), MAX_COMPARE_TAXA)) return()
    sources <- intersect(SOURCE_IDS, input$cs_sources %or% character(0))
    if (length(sources) < 2L) {
      showNotification(tr()("Choose at least two sources."), type = "warning")
      return()
    }
    m <- input$cs_metric
    if (length(m) != 1L || !m %in% METRICS) m <- "reciprocal"
    permutations <- suppressWarnings(as.integer(input$cs_perm))
    if (length(permutations) != 1L || is.na(permutations) || !permutations %in% COMPARE_PERMUTATIONS) permutations <- 999L
    seed <- suppressWarnings(as.integer(input$cs_seed))
    if (length(seed) != 1L || is.na(seed)) seed <- 1L
    cs_query(list(taxa = taxa, sources = sources, metric = m, permutations = permutations,
                  seed = seed, run = Sys.time()))
  })

  cs_result <- reactive({
    query <- cs_query()
    req(query)
    # Results of the same taxa, sources and settings are shared between
    # sessions for a while (each source is part of the key).
    key <- paste(paste(query$sources, collapse = ","), query$metric, query$permutations, query$seed,
                 paste(query$taxa, collapse = "\r"), sep = "\n")
    hit <- COMPARE_MEMO[[key]]
    if (!is.null(hit) && as.numeric(difftime(Sys.time(), hit$time, units = "secs")) < MEMO_TTL_SECONDS) {
      return(hit$result)
    }
    compare <- function() {
      incProgress(0.1, detail = tr()("Checking the sources"))
      down <- query$sources[!vapply(query$sources, function(s) isTRUE(source_up(s)), logical(1))]
      if (length(down) > 0L) return(list(query = query, unreachable = down))
      incProgress(0.2, detail = tr()("Resolving %d names in %d sources", length(query$taxa), length(query$sources)))
      computed <- run_query(with_seed(query$seed, compare_sources(
        query$taxa, sources = query$sources, metric = query$metric,
        permutations = query$permutations, progress = FALSE
      )))
      incProgress(0.7)
      if (!is.null(computed$error)) return(list(query = query, error = computed$error))
      cmp <- computed$value
      failed <- Filter(length, lapply(cmp$resolutions, function(res) res$input[res$status == "retrieval_error"]))
      list(query = query, cmp = cmp, failed = failed)
    }
    result <- withProgress(message = tr()("Comparing sources…"), value = 0, compare())
    if (!is.null(result$cmp) && length(result$failed) == 0L) {
      if (length(COMPARE_MEMO) >= COMPARE_MEMO_MAX) rm(list = ls(COMPARE_MEMO), envir = COMPARE_MEMO)
      assign(key, list(result = result, time = Sys.time()), envir = COMPARE_MEMO)
    }
    result
  })

  # Display name of a source in a comparison (with the Open Tree version).
  cs_source_label <- function(cmp, source) {
    res <- cmp$resolutions[[source]]
    if (is.null(res)) source_name(source) else res_source_name(res)
  }

  cs_agreement_table <- reactive({
    r <- cs_result()
    req(r$cmp)
    a <- r$cmp$agreement
    data.frame(source_a = a$source_a, source_b = a$source_b, n_taxa = a$n_taxa,
               spearman = a$spearman, mantel_p = a$p_value,
               metric = r$cmp$metric, permutations = r$cmp$permutations,
               stringsAsFactors = FALSE)
  })

  output$cs_result_ui <- renderUI({
    if (is.null(cs_query())) {
      return(placeholder(tr()("A taxonomic distance is a property of the classification it is computed from. This tab resolves the same names in two or three sources and shows how deep each lineage is in each one and how well their distance matrices agree (Spearman correlation and Mantel permutation test). Click Example to try it.")))
    }
    r <- cs_result()
    if (length(r$unreachable) > 0L) {
      return(div(class = "data-quality-notice notice-offline", role = "alert",
                 icon("plug-circle-xmark"),
                 tags$b(tr()("%s could not be reached.", paste(vapply(r$unreachable, source_name, character(1)), collapse = ", "))),
                 tags$br(),
                 tr()("The comparison needs every selected source. Please try again later, or leave that source out.")))
    }
    if (!is.null(r$error)) return(error_notice(r$error))
    cmp <- r$cmp
    sources <- names(cmp$resolutions)
    labels <- vapply(sources, function(s) cs_source_label(cmp, s), character(1))
    n_shared <- length(cmp$shared)
    tagList(
      div(class = "result-box mb-3",
          div(class = "result-label", tr()("Sources compared"),
              span(class = "metric-chip", metric_name(cmp$metric))),
          div(style = "font-weight:700; font-size:1.1rem;", paste(labels, collapse = " · ")),
          div(class = "result-meta mt-1",
              tr()("Taxa resolved in every source: %d of %d", n_shared, nrow(cmp$taxa)))
      ),
      if (length(r$failed) > 0L) lapply(names(r$failed), function(s) div(
        class = "data-quality-notice notice-offline", icon("plug-circle-xmark"),
        tags$b(tr()("Not retrieved: ")), paste(r$failed[[s]], collapse = ", "), tags$br(),
        tr()("%s could not be reached, so these names were not checked. Please try again later.", source_name(s)))),
      if (n_shared < 3L) div(class = "data-quality-notice",
          tr()("Fewer than three taxa were resolved in every source, so the distance matrices cannot be compared.")),
      card(
        card_header(tr()("Agreement between sources")),
        div(class = "p-2", DTOutput("cs_agreement")),
        div(class = "px-3 pb-2 result-meta fst-italic",
            if (cmp$permutations > 0L)
              tr()("Spearman correlation between the distances of the taxa resolved in every source; the Mantel p-value is the proportion of %d permutations (seed %d) whose correlation is at least the observed one.",
                   cmp$permutations, r$query$seed)
            else tr()("Spearman correlation between the distances of the taxa resolved in every source; the Mantel test was not run.")),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("cs_download_agreement", tr()("Agreement (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      ),
      card(
        class = "mt-3",
        card_header(tr()("Lineage depth in each source")),
        div(class = "p-2", DTOutput("cs_taxa_table")),
        div(class = "px-3 pb-2 result-meta fst-italic",
            tr()("Each source resolves the tree of life to a different depth, so compare the correlations rather than the depths.")),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("cs_download_taxa", tr()("Depths (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      ),
      div(class = "source-note mt-3",
          icon("book"), " ", tags$b(tr()("Cite the source:")),
          tags$ul(lapply(sources, function(s) tags$li(tags$b(labels[[s]]), ": ", source_info(s)$citation))))
    )
  })

  output$cs_agreement <- renderDT({
    r <- cs_result()
    req(r$cmp)
    a <- cs_agreement_table()
    shown <- data.frame(
      a = vapply(a$source_a, function(s) source_name(s), character(1)),
      b = vapply(a$source_b, function(s) source_name(s), character(1)),
      n = a$n_taxa, rho = round(a$spearman, 4), p = round(a$mantel_p, 4),
      stringsAsFactors = FALSE
    )
    datatable(shown, rownames = FALSE, selection = "none", class = "compact hover",
              colnames = c(tr()("Source A"), tr()("Source B"), tr()("Taxa"), "Spearman ρ", tr()("Mantel p")),
              options = list(dom = "t", scrollX = TRUE))
  })

  output$cs_taxa_table <- renderDT({
    r <- cs_result()
    req(r$cmp)
    taxa <- r$cmp$taxa
    sources <- names(r$cmp$resolutions)
    shown <- data.frame(input = taxa$input, stringsAsFactors = FALSE)
    headers <- tr()("Input")
    for (s in sources) {
      short <- source_name(s)
      shown[[paste0("status_", s)]] <- vapply(taxa[[paste0("status_", s)]], status_label, character(1))
      shown[[paste0("id_", s)]] <- taxa[[paste0("id_", s)]]
      shown[[paste0("depth_", s)]] <- taxa[[paste0("depth_", s)]]
      headers <- c(headers, paste0(tr()("Status"), " (", short, ")"), paste0("ID (", short, ")"),
                   paste0(tr()("Depth"), " (", short, ")"))
    }
    datatable(shown, rownames = FALSE, selection = "none", class = "compact hover",
              colnames = headers, options = list(pageLength = 15, dom = "tip", scrollX = TRUE))
  })

  output$cs_download_agreement <- csv_handler("taxodist-source-agreement.csv", function() cs_agreement_table())
  output$cs_download_taxa <- csv_handler("taxodist-source-depths.csv", function() {
    r <- cs_result()
    out <- r$cmp$taxa
    out$metric <- r$cmp$metric
    out
  })

  # ── Lineage Explorer ────────────────────────────────────────────────────────

  le_query <- reactiveVal(NULL)
  le_member <- reactiveVal(NULL)

  # `within` restricts a name to a clade; a click on a lineage node passes the
  # node's parent, and search results pass a numeric ID.
  # A prefixed identifier ("ott:770309") is always explored in its own source.
  explore <- function(taxon, within = current_within(), label = NULL, source = current_source()) {
    taxon <- normalize_name(taxon)
    if (!nzchar(taxon)) return()
    source <- source_of_id(taxon) %or% source
    updateTextInput(session, "le_taxon", value = label %or% taxon)
    le_member(NULL)
    le_query(list(taxon = taxon, within = within, label = label, source = source, run = Sys.time()))
  }

  observeEvent(input$le_run, explore(input$le_taxon))
  observeEvent(input$explore_node, {
    node <- input$explore_node
    req(is.character(node$name), nzchar(node$name))
    nav_select("main_tabs", "lineage")
    # The node belongs to the source of the lineage it was clicked in.
    source <- if (valid_source(node$source)) node$source else current_source()
    if (is.character(node$id) && is_source_id(node$id, source)) {
      explore(node$id, within = "", label = node$name, source = source)
    } else {
      explore(node$name, within = node$parent %or% "", label = node$name, source = source)
    }
  })

  le_lineage <- reactive({
    query <- le_query()
    req(query)
    resolved <- with_loading(run_query(resolve(query$taxon, query$within, query$source)))
    list(query = query, res = resolved$value, error = resolved$error)
  })

  observeEvent(input$le_member_run, {
    r <- le_lineage()
    clade <- normalize_name(input$le_clade_check)
    req(r$res, is_found(r$res$status[[1]]), nzchar(clade))
    le_member(list(
      run = r$query$run,
      taxon = r$query$label %or% r$res$input[[1]],
      clade = clade,
      member = tolower(clade) %in% tolower(trimws(r$res$lineage[[1]]))
    ))
  })

  output$le_result_ui <- renderUI({
    if (is.null(le_query())) return(placeholder(tr()("Enter a taxon name and click Get Lineage to see its classification from the root down to the taxon.")))
    r <- le_lineage()
    if (!is.null(r$error)) return(error_notice(r$error))
    res <- r$res
    if (!is_found(res$status[[1]])) return(resolution_notice(res))
    lin <- res$lineage[[1]]
    shown <- r$query$label %or% res$input[[1]]

    mem <- le_member()
    mem_ui <- if (!is.null(mem) && identical(mem$run, r$query$run)) {
      txt <- if (mem$member) tr()("%s IS a member of %s", mem$taxon, mem$clade)
      else tr()("%s is NOT a member of %s", mem$taxon, mem$clade)
      div(class = paste("membership-result", if (mem$member) "member" else "non-member"), role = "status", txt)
    }

    tagList(
      ambiguity_notes(res),
      taxon_images(res, 1L),
      card(
        card_header(tr()("Lineage of %s (%d nodes)", shown, length(lin)),
                    span(class = "metric-chip", paste("ID", res$id[[1]]))),
        div(class = "p-3",
            source_note(res),
            if (nzchar(r$query$within) && !is_source_id(r$query$taxon, resolution_source(res)))
              div(class = "result-meta mb-2", icon("filter"), " ", tr()("Names restricted to %s.", r$query$within)),
            div(style = "line-height:2.4;",
                lineage_nodes(lin, ranks = res$ranks[[1]], terminal_id = res$id[[1]],
                              source = resolution_source(res))),
            mem_ui,
            div(class = "result-actions", share_button("le_share"))
        )
      )
    )
  })

  observeEvent(input$le_share, {
    r <- le_lineage()
    req(r$res, is_found(r$res$status[[1]]))
    # A numeric ID reopens exactly this entry, even for homonyms.
    show_share_modal(list(tab = "lineage", taxon = r$res$id[[1]]), source = resolution_source(r$res))
  })

  # ── Search Database ─────────────────────────────────────────────────────────

  sd_result <- eventReactive(input$sd_run, {
    query <- normalize_name(input$sd_taxon)
    req(nzchar(query))
    if (!network()) return(list(query = query, offline = TRUE))
    with_loading({
      result <- run_query(taxo_search(query, verbose = FALSE))
      offline <- is.null(result$value) && !network(force = TRUE)
      list(query = query, results = result$value, error = result$error, offline = offline)
    })
  })

  output$sd_result_ui <- renderUI({
    # Before the first search the eventReactive has no value; show the hint.
    res <- if (isTruthy(input$sd_run)) sd_result() else NULL
    if (is.null(res)) return(placeholder(tr()("Search The Taxonomicon for a name to list the matching entries with their numeric IDs.")))
    if (isTRUE(res$offline)) return(offline_notice())
    if (!is.null(res$error)) return(error_notice(res$error))
    if (is.null(res$results) || nrow(res$results) == 0L) {
      return(div(class = "data-quality-notice", tr()("No matches found for '%s'.", res$query)))
    }
    card(
      card_header(tr()("Search results for '%s'", res$query)),
      div(class = "p-2", DTOutput("sd_table")),
      div(class = "px-3 pb-3 text-muted fst-italic small",
          tr()("Select a row to explore the lineage of that entry."))
    )
  })

  output$sd_table <- renderDT({
    res <- sd_result()
    req(res, res$results)
    datatable(
      res$results,
      options = list(pageLength = 10, dom = "tp", scrollX = TRUE),
      rownames = FALSE,
      selection = "single",
      colnames = c(tr()("Numeric ID"), tr()("Accepted Name / Rank"))
    ) |>
      formatStyle("id", fontWeight = "bold")
  })

  observeEvent(input$sd_table_rows_selected, {
    res <- sd_result()
    row <- input$sd_table_rows_selected
    req(res, res$results, length(row) == 1L)
    nav_select("main_tabs", "lineage")
    explore(res$results$id[[row]], within = "", source = "taxonomicon")
  })

  # ── Coverage Check ──────────────────────────────────────────────────────────

  cc_query <- reactiveVal(NULL)

  observeEvent(input$cc_example, {
    taxa <- c(sample(shuffle_pool, 4), "Fakeosaurus", "Imaginarius")
    updateTextAreaInput(session, "cc_taxa", value = paste(sample(taxa), collapse = "\n"))
  })

  observeEvent(input$cc_run, {
    taxa <- parse_taxa_input(input$cc_taxa)
    if (length(taxa) == 0L) {
      showNotification(tr()("Enter at least one taxon."), type = "warning")
      return()
    }
    if (too_many(length(taxa), MAX_COVERAGE_TAXA)) return()
    cc_query(list(taxa = taxa, within = current_within(), source = current_source(), run = Sys.time()))
  })

  cc_result <- reactive({
    query <- cc_query()
    req(query)
    resolved <- with_loading(run_query(resolve(query$taxa, query$within, query$source)))
    list(res = resolved$value, error = resolved$error, within = query$within)
  })

  output$cc_result_ui <- renderUI({
    if (is.null(cc_query())) return(placeholder(tr()("Paste a list of names and click Check Coverage to see which ones the selected source knows.")))
    r <- cc_result()
    if (!is.null(r$error)) return(error_notice(r$error))
    res <- r$res

    n_found    <- sum(is_found(res$status))
    n_notfound <- sum(res$status == "unresolved")
    n_unknown  <- sum(res$status == "retrieval_error")

    pills <- lapply(seq_len(nrow(res)), function(i) {
      status <- res$status[[i]]
      cls <- switch(status,
                    resolved = "cov-pill cov-found",
                    ambiguous = "cov-pill cov-found cov-ambiguous",
                    unresolved = "cov-pill cov-notfound",
                    "cov-pill cov-unknown")
      title <- if (identical(status, "ambiguous")) {
        tr()("“%s” matches %d entries in %s; using %s (ID %s).",
             res$input[[i]], res$n_candidates[[i]], source_name(resolution_source(res)),
             res$resolved_name[[i]], res$id[[i]])
      } else status_label(status)
      span(class = cls, title = title, res$input[[i]])
    })

    tagList(
      if (n_unknown > 0L) offline_notice(source_name(resolution_source(res))),
      div(class = "result-box mb-3",
          fluidRow(
            column(if (n_unknown > 0) 4 else 6,
                   div(class = "result-label", tr()("Found in %s", source_name(resolution_source(res)))),
                   div(class = "result-distance coverage-found-count", n_found)),
            column(if (n_unknown > 0) 4 else 6,
                   div(class = "result-label", tr()("Not found")),
                   div(class = "result-distance coverage-missing-count", n_notfound)),
            if (n_unknown > 0) column(4,
                   div(class = "result-label", tr()("Could not be checked")),
                   div(class = "result-distance coverage-unknown-count", n_unknown))
          )
      ),
      card(
        card_header(tr()("Coverage by taxon")),
        div(class = "p-3", pills),
        if (any(res$status == "ambiguous")) div(class = "px-3 pb-2 result-meta fst-italic",
            tr()("Names with a dashed outline match several entries; see the name resolution table below.")),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("cc_download_csv", tr()("Coverage (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      ),
      div(class = "mt-3", audit_ui(res, within = r$within))
    )
  })

  output$cc_download_csv <- csv_handler("taxodist-coverage.csv", function() {
    res <- cc_result()$res
    found <- ifelse(res$status == "retrieval_error", NA, is_found(res$status))
    data.frame(taxon = res$input, found = found, status = res$status, id = res$id,
               resolved_name = res$resolved_name, n_candidates = res$n_candidates)
  })

  # ── Filter by Clade ─────────────────────────────────────────────────────────

  fc_query <- reactiveVal(NULL)

  observeEvent(input$fc_example, {
    pick <- clade_examples[[sample(length(clade_examples), 1)]]
    updateTextAreaInput(session, "fc_taxa",  value = paste(pick$taxa,  collapse = "\n"))
    updateTextInput(session,    "fc_clade", value = pick$clade)
  })

  observeEvent(input$fc_run, {
    taxa  <- parse_taxa_input(input$fc_taxa)
    clade <- normalize_name(input$fc_clade)
    if (length(taxa) == 0L || !nzchar(clade)) {
      showNotification(tr()("Enter at least one taxon and a clade."), type = "warning")
      return()
    }
    if (too_many(length(taxa), MAX_FILTER_TAXA)) return()
    fc_query(list(taxa = taxa, clade = clade, within = current_within(), source = current_source(), run = Sys.time()))
  })

  fc_result <- reactive({
    query <- fc_query()
    req(query)
    resolved <- with_loading(run_query(resolve(query$taxa, query$within, query$source)))
    if (!is.null(resolved$error)) return(list(error = resolved$error))
    res <- resolved$value
    membership <- vapply(seq_len(nrow(res)), function(i) {
      if (!is_found(res$status[[i]])) NA else tolower(query$clade) %in% tolower(trimws(res$lineage[[i]]))
    }, logical(1))
    list(res = res, taxa = res$input, clade = query$clade, membership = membership, within = query$within)
  })

  output$fc_result_ui <- renderUI({
    if (is.null(fc_query())) return(placeholder(tr()("Enter a list of taxa and a clade, then click Filter to keep only the taxa inside that clade.")))
    r <- fc_result()
    if (!is.null(r$error)) return(error_notice(r$error))

    kept     <- r$taxa[r$membership %in% TRUE]
    excluded <- r$taxa[r$membership %in% FALSE]
    italic <- italic_lookup(r$res)
    make_tags <- function(taxa) lapply(taxa, function(t) span(class = paste("taxon-tag", if (isTRUE(italic[t])) "sci"), t))
    none <- div(class = "text-muted fst-italic small", tr()("none"))

    tagList(
      div(class = "result-box mb-3",
          div(class = "result-label", tr()("Clade filter")),
          div(style = "font-weight:600; font-size:1.2rem;", sci(r$clade)),
          div(class = "result-meta mt-1",
              tr()("%d of %d taxa retained", length(kept), length(r$taxa)))
      ),
      resolution_notice(r$res),
      card(
        card_header(tr()("Results")),
        div(class = "p-3",
            div(class = "result-label mb-1", tr()("In %s (%d)", r$clade, length(kept))),
            if (length(kept) > 0) div(make_tags(kept)) else none,
            hr(class = "section-divider"),
            div(class = "result-label mb-1", tr()("Not in %s (%d)", r$clade, length(excluded))),
            if (length(excluded) > 0) div(make_tags(excluded)) else none
        ),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("fc_download_csv", tr()("Result (CSV)"), class = "btn btn-outline-secondary btn-sm"))
      ),
      div(class = "mt-3", audit_ui(r$res, within = r$within))
    )
  })

  output$fc_download_csv <- csv_handler("taxodist-clade-filter.csv", function() {
    r <- fc_result()
    data.frame(taxon = r$taxa, clade = r$clade, member = unname(r$membership), status = r$res$status)
  })

  # ── Bundles ─────────────────────────────────────────────────────────────────

  read_bundle <- function(upload) {
    if (is.null(upload)) return(NULL)
    run_query(read_taxodist_bundle(upload$datapath))
  }
  bu_main <- reactive(read_bundle(input$bu_file))
  bu_other <- reactive(read_bundle(input$bu_compare))

  bu_tree <- reactive({
    loaded <- bu_main()
    bundle <- loaded$value
    req(bundle)
    found <- is_found(bundle$resolution$status)
    if (sum(found) < 2L || sum(found) > MAX_BUNDLE_PLOT_TAXA) return(list(tree = NULL, error = NULL))
    built <- run_query(taxo_tree(bundle$resolution[found, ], progress = FALSE))
    list(tree = built$value, error = built$error)
  })

  output$bu_result_ui <- renderUI({
    loaded <- bu_main()
    if (is.null(loaded)) {
      return(placeholder(tr()("Open a bundle to see its names, lineages and distances.")))
    }
    if (!is.null(loaded$error)) {
      return(error_notice(loaded$error, tr()("This file is not a valid taxodist bundle.")))
    }
    bundle <- loaded$value
    res <- bundle$resolution
    m <- metric_of_bundle(bundle)
    mat <- as.matrix(bundle$matrix)
    n <- nrow(mat)
    complete <- n >= 2L && all(is.finite(mat))
    software <- bundle$software
    tree <- bu_tree()

    other <- bu_other()
    comparison_ui <- if (!is.null(other)) {
      if (!is.null(other$error)) {
        error_notice(other$error, tr()("The second file is not a valid taxodist bundle."))
      } else {
        cmp <- run_query(compare_bundles(other$value, bundle))
        if (!is.null(cmp$error)) error_notice(cmp$error) else comparison_card(cmp$value)
      }
    }

    tagList(
      div(class = "result-box mb-3",
          div(class = "result-label", tr()("Analysis bundle")),
          div(style = "font-weight:700; font-size:1.2rem;",
              tr()("%d taxa", n), span(class = "metric-chip", if (is.na(m)) "?" else metric_name(m))),
          tags$dl(class = "bundle-meta",
                  tags$dt(tr()("Created")), tags$dd(bundle$created_at),
                  tags$dt(tr()("Software")), tags$dd(paste(software$name, software$version, paste0("(", software$language, ")"))),
                  tags$dt(tr()("Source")), tags$dd(bundle$source$name %or% "—",
                                                    if (!is.na(bundle$source$retrieved_at %or% NA)) paste0(" — ", tr()("retrieved %s", bundle$source$retrieved_at))),
                  tags$dt(tr()("Metric")), tags$dd(bundle$metric$definition %or% "—"),
                  tags$dt(tr()("Schema")), tags$dd(bundle$schema_version)),
          div(class = "result-meta mt-2", icon("circle-check"), " ",
              tr()("Distances verified against the stored lineages; no request was sent to any taxonomic source."))
      ),
      comparison_ui,
      audit_ui(res, pickable = FALSE),
      card(
        card_header(tr()("Distance Matrix")),
        if (n <= MAX_BUNDLE_TABLE_TAXA) div(class = "p-2", DTOutput("bu_table"))
        else div(class = "p-3 text-muted fst-italic", tr()("The matrix is too large to display here (%d taxa); download it as CSV.", n)),
        div(class = "px-3 pb-3 result-actions",
            downloadButton("bu_download_csv", tr()("Matrix (CSV)"), class = "btn btn-outline-secondary btn-sm"),
            if (!is.null(tree$tree)) downloadButton("bu_download_newick", tr()("Tree (Newick)"), class = "btn btn-outline-secondary btn-sm"))
      ),
      if (n >= 2L && n <= MAX_BUNDLE_PLOT_TAXA) fluidRow(
        class = "mt-3",
        column(6, card(card_header(tr()("Classification tree")),
                       div(class = "p-2", plotOutput("bu_tree_plot", height = paste0(max(350, n * 30), "px"))))),
        column(6, card(card_header(tr()("Ordination (PCoA)")),
                       div(class = "p-2", plotOutput("bu_pcoa", height = paste0(max(350, n * 30), "px")))))
      )
    )
  })

  change_label <- function(change) {
    switch(change,
           unchanged = tr()("unchanged"), added = tr()("added"), removed = tr()("removed"),
           status_changed = tr()("status changed"), id_changed = tr()("entry changed"),
           lineage_changed = tr()("lineage changed"), change)
  }

  comparison_card <- function(cmp) {
    taxa <- cmp$taxa
    changed <- taxa[taxa$change != "unchanged", , drop = FALSE]
    card(
      class = "mb-3",
      card_header(tr()("Comparison with the second bundle")),
      div(class = "p-3",
          div(class = "result-meta mb-2",
              tr()("Second bundle created %s; this bundle created %s.", cmp$created_old, cmp$created_new)),
          div(class = "result-meta mb-2",
              tr()("%d taxa compared, %d changed; %d distances changed.",
                   nrow(taxa), nrow(changed), nrow(cmp$distances))),
          if (nrow(changed) == 0L && nrow(cmp$distances) == 0L)
            div(class = "membership-result member", tr()("No taxon changed between the two bundles.")),
          if (nrow(changed) > 0L) tagList(
            div(class = "result-label mt-2 mb-1", tr()("Changed taxa")),
            div(style = "overflow-x:auto;",
                tags$table(class = "table table-sm audit-table",
                           tags$thead(tags$tr(tags$th(tr()("Input")), tags$th(tr()("Change")),
                                              tags$th(tr()("Status")), tags$th(tr()("Taxonomicon ID")),
                                              tags$th(tr()("Depth")))),
                           tags$tbody(lapply(seq_len(nrow(changed)), function(i) {
                             row <- changed[i, ]
                             arrow <- function(a, b) paste(ifelse(is.na(a), "—", a), "→", ifelse(is.na(b), "—", b))
                             tags$tr(tags$td(class = "taxon-cell", sci(row$input)),
                                     tags$td(change_label(row$change)),
                                     tags$td(class = "mono", arrow(row$status_old, row$status_new)),
                                     tags$td(class = "mono", arrow(row$id_old, row$id_new)),
                                     tags$td(class = "mono", arrow(row$depth_old, row$depth_new)))
                           }))))
          ),
          if (nrow(cmp$distances) > 0L) tagList(
            div(class = "result-label mt-2 mb-1", tr()("Changed distances")),
            DTOutput("bu_distance_changes")
          )
      )
    )
  }

  bu_comparison <- reactive({
    main <- bu_main()
    other <- bu_other()
    req(main$value, other$value)
    run_query(compare_bundles(other$value, main$value))$value
  })

  output$bu_distance_changes <- renderDT({
    cmp <- bu_comparison()
    req(cmp)
    d <- cmp$distances
    out <- data.frame(d$taxon_a, d$taxon_b, format_distance(d$distance_old), format_distance(d$distance_new))
    datatable(out, rownames = FALSE, selection = "none", class = "compact hover",
              colnames = c(tr()("Taxon A"), tr()("Taxon B"), tr()("Second bundle"), tr()("This bundle")),
              options = list(pageLength = 10, dom = "tip", scrollX = TRUE))
  })

  output$bu_table <- renderDT({
    loaded <- bu_main()
    req(loaded$value)
    matrix_dt(as.matrix(loaded$value$matrix))
  })

  output$bu_tree_plot <- renderPlot({
    tree <- bu_tree()
    validate(need(is.null(tree$error),
                  paste(tr()("The classification tree could not be built:"), clean_message(tree$error %or% ""))))
    validate(need(!is.null(tree$tree), tr()("The classification tree could not be built.")))
    tree_plot(tree$tree, plot_palette())
  }, bg = "transparent")

  output$bu_pcoa <- renderPlot({
    loaded <- bu_main()
    req(loaded$value)
    mat <- loaded$value$matrix
    validate(need(all(is.finite(mat)), tr()("Ordination requires a complete matrix with finite distances.")))
    pcoa_plot(mat, plot_palette())
  }, bg = "transparent")

  output$bu_download_csv <- downloadHandler(
    filename = function() "taxodist-bundle-matrix.csv",
    content = function(file) matrix_csv(as.matrix(bu_main()$value$matrix), file)
  )

  output$bu_download_newick <- downloadHandler(
    filename = function() "taxodist-bundle-tree.nwk",
    content = function(file) writeLines(ape::write.tree(bu_tree()$tree), file)
  )

  # ── Links that open a prepared query (?tab=...&a=...&b=...&metric=...) ─────

  observeEvent(session$clientData$url_search, once = TRUE, priority = -10, {
    params <- parseQueryString(session$clientData$url_search)
    if (length(params) == 0L) return()
    if (!is.null(params$lang) && params$lang %in% LANGUAGES) {
      updateSelectInput(session, "selected_language", selected = params$lang)
    }
    if (!is.null(params$metric) && params$metric %in% METRICS) {
      metric(params$metric)
      updateSelectInput(session, "metric", selected = params$metric)
    }
    within <- normalize_name(params$within %or% "")
    updateTextInput(session, "within", value = within)
    source <- if (valid_source(params$source)) params$source else DEFAULT_SOURCE
    updateSelectInput(session, "source", selected = source)
    tab <- params$tab
    if (identical(tab, "pairwise") && !is.null(params$a) && !is.null(params$b)) {
      nav_select("main_tabs", "pairwise")
      run_pairwise(params$a, params$b, within = within, source = source)
    } else if (identical(tab, "lineage") && !is.null(params$taxon)) {
      nav_select("main_tabs", "lineage")
      explore(params$taxon, within = within, source = source)
    } else if (identical(tab, "matrix") && !is.null(params$taxa)) {
      taxa <- parse_taxa_input(params$taxa)
      if (length(taxa) >= 2L && length(taxa) <= MAX_MATRIX_TAXA) {
        nav_select("main_tabs", "matrix")
        updateTextAreaInput(session, "dm_taxa", value = paste(taxa, collapse = "\n"))
        dm_query(list(taxa = taxa, within = within, source = source, run = Sys.time()))
      }
    } else if (identical(tab, "compare")) {
      nav_select("main_tabs", "compare")
    } else if (identical(tab, "community")) {
      nav_select("main_tabs", "community")
    }
  })
}

shinyApp(ui, server)
