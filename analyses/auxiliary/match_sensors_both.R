# Local, narrowly scoped correction of the installed spectrolab method.
# Does not assign into the package namespace or replace its registered method.
# Changes only the top-level branch that skips factor_mat[[2]] on overlap data.
make_match_sensors_both <- function(method = NULL) {
  if (is.null(method)) {
    if (!requireNamespace("spectrolab", quietly = TRUE)) stop("spectrolab is required")
    method <- utils::getS3method("match_sensors", "spectra", envir = asNamespace("spectrolab"))
  }
  if (!is.function(method) || !is.call(body(method))) stop("Expected an R function with an inspectable body")
  parts <- as.list(body(method))
  normalize <- function(expr) gsub("[[:space:]]", "", paste(deparse(expr, width.cutoff = 500), collapse = ""))
  target <- "is.na(y$overlap)|length(factor_mat)==1"
  hits <- which(vapply(parts, function(expr) {
    is.call(expr) && identical(expr[[1]], as.name("if")) && identical(normalize(expr[[2]]), target)
  }, logical(1)))
  if (length(hits) != 1L) stop(
    "The installed match_sensors method differs from the inspected version. No patch was applied; inspect its body before adapting the local correction.")
  # Keep window selection, splice factors, tapering, and fixed-detector handling
  # unchanged. Both calculated factors now reach the existing application loop.
  parts[[hits]] <- quote(iter <- seq_along(factor_mat))
  patched <- method
  body(patched) <- as.call(parts)
  if (!identical(environment(patched), environment(method))) stop("Original method environment was not retained")
  attr(patched, "iherbspec_patch") <- "apply_all_calculated_detector_factors"
  patched
}
