# Rebuild the caches shipped with the app.
#
# Run this from the taxodist_app folder before every deployment, with the same
# taxodist version that shinyapps.io will install (>= 1.1.0):
#
#   Rscript build_cache.R
#
# It writes
#   * lineage-cache.rds    - the taxodist lineage cache (save_cache()), with
#                            the node ranks used by the "ranked" metric, and
#                            the Open Tree / NCBI lineages of the example taxa;
#   * resolution-cache.rds - taxo_resolve() records of the example taxa in
#                            every taxonomic source (memo keys start with the
#                            source), so they resolve without any request;
#   * lineage-cache.dcf    - the taxodist version and a summary.
# The app loads both caches only when lineage-cache.dcf records the installed
# taxodist version, so data parsed by an older version is never used.
#
# The Taxonomicon is required: when it is unreachable nothing is written and
# the existing caches are kept. The Open Tree Taxonomy and the NCBI Taxonomy
# are optional: names that could not be retrieved from them are simply not
# cached (the app then queries those sources when the names are used).
#
# Requests are throttled by taxodist (0.25 s between requests; NCBI 0.4 s).

library(taxodist)
source(file.path("R", "examples.R"))
source(file.path("R", "resolution.R"))

if (!isTRUE(taxonomicon_available(timeout = 10))) {
  stop("The Taxonomicon is unreachable; the existing caches were left unchanged. ",
       "Run build_cache.R again later.", call. = FALSE)
}

taxa <- all_example_taxa()
clear_cache()
collapse <- function(x) paste(x, collapse = ", ")

resolve_source <- function(source) {
  message("Resolving ", length(taxa), " taxa with ", source_info(source)$name, "...")
  res <- tryCatch(
    suppressWarnings(taxo_resolve(taxa, ambiguity = "first", progress = TRUE, source = source)),
    error = function(e) {
      message("  failed: ", conditionMessage(e))
      NULL
    }
  )
  res
}

resolutions <- lapply(stats::setNames(SOURCE_IDS, SOURCE_IDS), resolve_source)
if (is.null(resolutions$taxonomicon) ||
    all(resolutions$taxonomicon$status == "retrieval_error")) {
  stop("The Taxonomicon could not be queried; the existing caches were left unchanged.",
       call. = FALSE)
}

memo <- list()
for (source in SOURCE_IDS) {
  res <- resolutions[[source]]
  if (is.null(res)) next
  records <- resolution_records(res)
  keep <- res$status != "retrieval_error"
  keys <- vapply(taxa[keep], memo_key, character(1), within = NULL, source = source)
  memo <- c(memo, stats::setNames(records[keep], keys))
}
saveRDS(memo, "resolution-cache.rds")
save_cache("lineage-cache.rds")

status <- resolutions$taxonomicon$status
count_ok <- function(source) {
  res <- resolutions[[source]]
  if (is.null(res)) return(0L)
  sum(res$status %in% c("resolved", "ambiguous"))
}
ott_name <- if (is.null(resolutions$ott)) NA_character_ else attr(resolutions$ott, "source", exact = TRUE)

write.dcf(
  data.frame(
    taxodist_version = as.character(packageVersion("taxodist")),
    generated_on = format(Sys.Date()),
    taxa_total = length(taxa),
    resolved = sum(status == "resolved"),
    ambiguous = collapse(taxa[status == "ambiguous"]),
    unresolved = collapse(taxa[status == "unresolved"]),
    retrieval_errors = collapse(taxa[status == "retrieval_error"]),
    ott_found = count_ok("ott"),
    ott_version = ott_name,
    ncbi_found = count_ok("ncbi")
  ),
  "lineage-cache.dcf"
)

message("The Taxonomicon - resolved: ", sum(status == "resolved"), " of ", length(taxa))
if (any(status == "ambiguous")) message("Ambiguous: ", collapse(taxa[status == "ambiguous"]))
if (any(status == "unresolved")) message("Unresolved: ", collapse(taxa[status == "unresolved"]))
if (any(status == "retrieval_error")) {
  message("Retrieval errors (not cached, run again later): ",
          collapse(taxa[status == "retrieval_error"]))
}
message("Open Tree Taxonomy - found: ", count_ok("ott"), " of ", length(taxa),
        if (!is.na(ott_name)) paste0(" (", ott_name, ")") else "")
message("NCBI Taxonomy - found: ", count_ok("ncbi"), " of ", length(taxa))
pool_ambiguous <- intersect(shuffle_pool, taxa[status == "ambiguous"])
if (length(pool_ambiguous) > 0L) {
  warning("Shuffle-pool names are ambiguous; replace them in R/examples.R: ",
          collapse(pool_ambiguous), call. = FALSE)
}
