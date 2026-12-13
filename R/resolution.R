# Taxon resolution helpers shared by app.R and build_cache.R. Shiny sources
# files in R/ automatically before app.R runs.
#
# taxo_resolve() always searches the chosen source for names, so the app keeps
# a process-wide memo of resolved records (shared by all sessions; the records
# contain public taxonomy only). build_cache.R ships a pre-built memo for the
# example taxa so that they resolve without any network request.
#
# Every memo key starts with the taxonomic source, so records retrieved from
# different classifications (see taxodist::taxo_sources()) are never mixed.

RESOLUTION_MEMO <- new.env(parent = emptyenv())
MEMO_TTL_SECONDS <- 7 * 24 * 3600
MEMO_MAX_ENTRIES <- 20000L

# The sources of the installed taxodist, so the app follows the package.
SOURCE_TABLE <- taxodist::taxo_sources()
SOURCE_IDS <- SOURCE_TABLE$id
DEFAULT_SOURCE <- "taxonomicon"

normalize_name <- function(x) gsub("\\s+", " ", trimws(x))
is_numeric_id <- function(x) grepl("^[0-9]+$", x)

valid_source <- function(source) {
  is.character(source) && length(source) == 1L && !is.na(source) && source %in% SOURCE_IDS
}

# An identifier of `source`: a number for The Taxonomicon, a number with or
# without the source prefix ("ott:770309", "ncbi:9606") for the others, except
# the Catalogue of Life, whose identifiers are alphanumeric and always prefixed.
is_source_id <- function(x, source = DEFAULT_SOURCE) {
  if (identical(source, "taxonomicon")) return(is_numeric_id(x))
  if (identical(source, "col")) return(grepl("^col:[A-Za-z0-9]+$", x))
  grepl(paste0("^(", source, ":)?[0-9]+$"), x)
}

# Any identifier the app accepts as a candidate choice.
is_any_source_id <- function(x) {
  Reduce(`|`, lapply(SOURCE_IDS[SOURCE_IDS != "taxonomicon"], function(s) is_source_id(x, s)),
         is_numeric_id(x) & FALSE)
}

# The source an identifier belongs to, from its prefix (NULL for a bare
# number, which can be a Taxonomicon ID or an unprefixed ID of another source).
source_of_id <- function(id) {
  if (!is.character(id) || length(id) != 1L || is.na(id)) return(NULL)
  prefixed <- SOURCE_TABLE$id_prefix != "" & startsWith(id, SOURCE_TABLE$id_prefix)
  if (any(prefixed)) SOURCE_TABLE$id[prefixed][[1L]] else NULL
}

# Name and URL of every source (the Open Tree Taxonomy version is only known
# after a request and is taken from the resolution itself).
source_info <- function(source) {
  sources <- taxodist::taxo_sources()
  row <- sources[sources$id == source, , drop = FALSE]
  if (nrow(row) == 0L) row <- sources[sources$id == DEFAULT_SOURCE, , drop = FALSE]
  as.list(row[1L, ])
}

# Numeric IDs are never filtered by `within` in taxo_resolve(), so their key
# ignores it.
memo_key <- function(name, within = NULL, source = DEFAULT_SOURCE) {
  name <- normalize_name(name)
  if (is_source_id(name, source) || is.null(within) || !nzchar(trimws(within))) within <- ""
  paste0(source, "\r", tolower(normalize_name(within)), "\r", name)
}

memo_get <- function(key) {
  entry <- RESOLUTION_MEMO[[key]]
  if (is.null(entry)) return(NULL)
  if (!isTRUE(entry$bundled) &&
      as.numeric(difftime(Sys.time(), entry$time, units = "secs")) > MEMO_TTL_SECONDS) {
    rm(list = key, envir = RESOLUTION_MEMO)
    return(NULL)
  }
  entry$record
}

memo_set <- function(key, record, bundled = FALSE) {
  if (length(RESOLUTION_MEMO) >= MEMO_MAX_ENTRIES) {
    stale <- Filter(function(k) !isTRUE(RESOLUTION_MEMO[[k]]$bundled), ls(RESOLUTION_MEMO))
    rm(list = stale, envir = RESOLUTION_MEMO)
  }
  assign(key, list(record = record, time = Sys.time(), bundled = bundled), envir = RESOLUTION_MEMO)
}

empty_candidates <- function() {
  data.frame(id = character(), name = character(), stringsAsFactors = FALSE)
}

failed_record <- function(input, status = "retrieval_error") {
  list(
    input = input, resolved_name = NA_character_, id = NA_character_,
    status = status, n_candidates = 0L, lineage_depth = NA_integer_,
    lineage = NULL, candidates = empty_candidates(), ranks = NULL,
    retrieved_at = NA_character_, source_name = NA_character_,
    source_url = NA_character_
  )
}

# One plain list per row of a taxodist_resolution object. The source recorded
# by taxo_resolve() (with the Open Tree Taxonomy version) is kept in every
# record.
resolution_records <- function(res) {
  has_ranks <- "ranks" %in% names(res)
  attr_or_na <- function(name) {
    value <- attr(res, name, exact = TRUE)
    if (is.null(value) || length(value) != 1L) NA_character_ else as.character(value)
  }
  retrieved <- attr_or_na("retrieved_at")
  source_name <- attr_or_na("source")
  source_url <- attr_or_na("source_url")
  lapply(seq_len(nrow(res)), function(i) {
    list(
      input = res$input[[i]],
      resolved_name = res$resolved_name[[i]],
      id = res$id[[i]],
      status = res$status[[i]],
      n_candidates = as.integer(res$n_candidates[[i]]),
      lineage_depth = as.integer(res$lineage_depth[[i]]),
      lineage = res$lineage[[i]],
      candidates = res$candidates[[i]],
      ranks = if (has_ranks) res$ranks[[i]] else NULL,
      retrieved_at = retrieved,
      source_name = source_name,
      source_url = source_url
    )
  })
}

# Rebuild a taxodist_resolution object (the structure documented in
# ?taxo_resolve) from records of one source.
make_resolution <- function(records, source = DEFAULT_SOURCE) {
  chr <- function(field) vapply(records, function(r) {
    value <- r[[field]]
    if (is.null(value) || length(value) == 0L) NA_character_ else as.character(value)
  }, character(1))
  int <- function(field) vapply(records, function(r) {
    value <- r[[field]]
    if (is.null(value) || length(value) == 0L) NA_integer_ else as.integer(value)
  }, integer(1))
  out <- data.frame(
    input = chr("input"),
    resolved_name = chr("resolved_name"),
    id = chr("id"),
    status = chr("status"),
    n_candidates = int("n_candidates"),
    lineage_depth = int("lineage_depth"),
    stringsAsFactors = FALSE
  )
  out$lineage <- I(lapply(records, function(r) r$lineage))
  out$candidates <- I(lapply(records, function(r) {
    if (is.null(r$candidates)) empty_candidates() else r$candidates
  }))
  out$ranks <- I(lapply(records, function(r) {
    if (is.null(r$lineage)) NULL else r$ranks
  }))
  class(out) <- c("taxodist_resolution", "data.frame")
  retrieved <- chr("retrieved_at")
  retrieved <- retrieved[!is.na(retrieved)]
  # The source name recorded with the records (for the Open Tree Taxonomy it
  # includes the taxonomy version); the most recent one when they differ.
  info <- source_info(source)
  names_seen <- chr("source_name")
  urls_seen <- chr("source_url")
  known <- which(!is.na(names_seen) & chr("status") != "retrieval_error")
  if (length(known) > 0L) {
    latest <- known[order(chr("retrieved_at")[known], decreasing = TRUE, na.last = TRUE)][[1L]]
    source_name <- names_seen[[latest]]
    source_url <- if (is.na(urls_seen[[latest]])) info$url else urls_seen[[latest]]
  } else {
    source_name <- info$name
    source_url <- info$url
  }
  attr(out, "source") <- source_name
  attr(out, "source_url") <- source_url
  attr(out, "retrieved_at") <- if (length(retrieved)) min(retrieved) else
    format(Sys.time(), tz = "UTC", usetz = TRUE)
  attr(out, "source_id") <- source
  out
}

# The source identifier (see taxodist::taxo_sources()) of a resolution.
resolution_source <- function(res) {
  source <- attr(res, "source_id", exact = TRUE)
  if (valid_source(source)) return(source)
  name <- attr(res, "source", exact = TRUE)
  if (is.character(name) && length(name) == 1L && !is.na(name)) {
    # The recorded name may carry a version after the name of the source.
    known <- startsWith(name, SOURCE_TABLE$name)
    if (any(known)) return(SOURCE_TABLE$id[known][[1L]])
  }
  DEFAULT_SOURCE
}

# Run a taxodist call with its messages and warnings muted.
quietly <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage")
  )
}

# Resolve names or identifiers with the memo.
#
# `source` is the taxonomic source (an id of taxodist::taxo_sources()).
# `overrides` maps an input name to the identifier chosen by the user among
# its candidates; the record keeps the original candidate list (with the
# chosen ID first), so the result remains a valid, auditable resolution.
# `network` is a function returning whether the source may be queried; it is
# called at most once, and only when a name is not memoized. When the server
# is unreachable, uncached names are reported as "retrieval_error" without
# waiting for request timeouts.
resolve_cached <- function(taxa, within = NULL, overrides = list(),
                           network = function(force = FALSE) TRUE,
                           source = DEFAULT_SOURCE) {
  if (!valid_source(source)) stop("Unknown taxonomic source.")
  within <- if (is.null(within) || !nzchar(trimws(within))) NULL else normalize_name(within)
  network_ok <- NULL
  can_query <- function() {
    if (is.null(network_ok)) network_ok <<- isTRUE(network())
    network_ok
  }

  cached_ids <- NULL
  is_cached_id <- function(query) {
    if (!identical(source, "taxonomicon") || !is_numeric_id(query)) return(FALSE)
    if (is.null(cached_ids)) {
      cached_ids <<- tryCatch(quietly(cache_info())$ids, error = function(e) character(0))
    }
    query %in% cached_ids
  }

  resolve_one <- function(query) {
    key <- memo_key(query, within, source)
    hit <- memo_get(key)
    if (!is.null(hit)) return(hit)
    # A numeric ID whose lineage is in the taxodist cache (for example a
    # candidate of a cached ambiguous name) resolves without any request.
    if (!is_cached_id(query) && !can_query()) return(failed_record(query))
    res <- tryCatch(
      quietly(taxo_resolve(
        query, ambiguity = "first", progress = FALSE,
        within = if (is_source_id(query, source)) NULL else within,
        source = source
      )),
      error = function(e) NULL
    )
    if (is.null(res) || nrow(res) != 1L) return(failed_record(query))
    record <- resolution_records(res)[[1L]]
    if (identical(record$status, "retrieval_error")) {
      # The server may have gone down: check again before the next name.
      network_ok <<- isTRUE(network(force = TRUE))
    } else {
      memo_set(key, record)
    }
    record
  }

  records <- lapply(normalize_name(taxa), function(name) {
    chosen <- overrides[[name]]
    base <- resolve_one(name)
    if (!is.null(chosen) && is_source_id(chosen, source) && !identical(chosen, base$id)) {
      picked <- resolve_one(chosen)
      if (picked$status %in% c("resolved", "ambiguous")) {
        chosen <- picked$id
        candidates <- base$candidates
        if (is.null(candidates) || nrow(candidates) == 0L) candidates <- empty_candidates()
        if (chosen %in% candidates$id) {
          candidates <- candidates[c(which(candidates$id == chosen), which(candidates$id != chosen)), , drop = FALSE]
        } else {
          candidates <- rbind(
            data.frame(id = chosen, name = picked$resolved_name, stringsAsFactors = FALSE),
            candidates
          )
        }
        rownames(candidates) <- NULL
        base <- list(
          input = name,
          resolved_name = picked$resolved_name,
          id = chosen,
          status = if (nrow(candidates) > 1L) "ambiguous" else "resolved",
          n_candidates = nrow(candidates),
          lineage_depth = picked$lineage_depth,
          lineage = picked$lineage,
          candidates = candidates,
          ranks = picked$ranks,
          retrieved_at = picked$retrieved_at,
          source_name = picked$source_name,
          source_url = picked$source_url
        )
      }
    }
    base$input <- name
    base
  })
  make_resolution(records, source)
}

# Load a memo written by build_cache.R. Keys written by app versions before
# the source selector ("<within>\r<name>") are The Taxonomicon's.
load_resolution_memo <- function(file) {
  memo <- readRDS(file)
  if (!is.list(memo) || is.null(names(memo))) stop("Invalid resolution cache.")
  for (key in names(memo)) {
    full_key <- if (lengths(regmatches(key, gregexpr("\r", key, fixed = TRUE))) == 1L) {
      paste0(DEFAULT_SOURCE, "\r", key)
    } else {
      key
    }
    memo_set(full_key, memo[[key]], bundled = TRUE)
  }
  invisible(length(memo))
}
