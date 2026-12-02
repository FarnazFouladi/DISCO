## ---- readme-workers ----
disco_workers <- function(override = Sys.getenv("DISCO_WORKERS"),
                          cores = parallel::detectCores()) {
  if (!nzchar(override)) {
    if (is.na(cores)) return(1L)
    return(max(1L, min(12L, cores - 1L)))
  }

  workers <- suppressWarnings(as.integer(override))
  if (!grepl("^[0-9]+$", override) || is.na(workers) || workers < 1L) {
    stop("DISCO_WORKERS must be a positive integer.", call. = FALSE)
  }
  workers
}
