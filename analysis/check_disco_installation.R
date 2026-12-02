# Fail before expensive analyses if library(DISCO) loads an older output schema.
check_disco_installation <- function(disco_fun = DISCO::disco) {
  if (!requireNamespace("DISCO", quietly = TRUE))
    stop("Install DISCO from this repository first: R CMD INSTALL .", call. = FALSE)
  directory <- tempfile("disco-installation-check-")
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  x <- matrix(sin(seq_len(72)), nrow = 24,
              dimnames = list(NULL, c("a", "b", "c")))
  result <- tryCatch(suppressMessages(disco_fun(
    data1 = list(x), data2 = list(cos(x)),
    empirically_derive_threshold = FALSE, cooccur = 20,
    output_dir = directory, prefix = "check"
  )), error = identity)
  columns <- c("Feature", "Pairs", "DISCO_score", "DISCO_p", "DISCO_q")
  compatible <- !inherits(result, "error") &&
    identical(names(result$disco), columns) &&
    is.numeric(result$disco$DISCO_score) &&
    all(c("feature_1", "feature_2") %in% names(result$cor_diff)) &&
    length(result$output_files) >= 2L &&
    all(endsWith(result$output_files, ".csv"))
  if (!compatible) stop(
    "The installed DISCO package at ", find.package("DISCO"),
    " does not provide the current output format. From the repository root, run ",
    "'R CMD INSTALL .', restart R, and rerun the workflow.", call. = FALSE
  )
  invisible(TRUE)
}
