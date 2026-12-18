# Pure helpers for shared-folder master-file creation. Uses base R only.
sf_resample <- function(x, w, target = seq(400, 2400, 5), fwhm_nm = 5, max_gap_nm = 5) {
  x <- as.matrix(x); w <- as.numeric(w); target <- as.numeric(target)
  if (!is.numeric(x) || ncol(x) != length(w) || !nrow(x) || length(w) < 2L ||
      any(!is.finite(w)) || any(!is.finite(x)) || any(diff(w) <= 0)) stop("Resampling requires finite spectra and unique increasing wavelengths")
  if (!length(target) || any(!is.finite(target)) || any(diff(target) <= 0)) stop("Invalid output wavelength grid")
  if (length(fwhm_nm) != 1L || !is.finite(fwhm_nm) || fwhm_nm <= 0 ||
      length(max_gap_nm) != 1L || !is.finite(max_gap_nm) || max_gap_nm <= 0) stop("Invalid FWHM or source-gap limit")
  sigma <- fwhm_nm / (2 * sqrt(2 * log(2)))
  if (any(target - 3 * sigma < min(w) - 1e-8 | target + 3 * sigma > max(w) + 1e-8))
    stop("Native coverage does not support complete endpoint Gaussian windows. For FWHM=5 nm and 400-2400 nm output, retain bands to at least about 393.63-2406.37 nm.")
  use <- w >= min(target) - 3 * sigma - max_gap_nm & w <= max(target) + 3 * sigma + max_gap_nm
  if (any(diff(w[use]) > max_gap_nm + 1e-8)) stop("Source gap exceeds max_source_gap_nm in the working wavelength range")
  # Discrete Gaussian channel weights match the earlier CWT target-band
  # resampling convention. Output spacing and target FWHM are independent.
  weights <- vapply(target, function(center) {
    z <- exp(-0.5 * ((w - center) / sigma)^2)
    z / sum(z)
  }, numeric(length(w)))
  result <- x %*% weights
  colnames(result) <- as.character(target)
  result
}

sf_subset_metadata <- function(m, row, review, clean) {
  fields <- intersect(c("herbariumCode", "instrumentModel", "opticalSetupDescription", "measurementAreaDiameter",
    "lensFieldOfView", "distanceTargetToSensor", "angleLightToSensor"), intersect(names(m), names(review)))
  repeated <- sum(review$source_folder == row$source_folder & review$metadata_file == row$metadata_file) > 1L
  if (repeated) {
    if (!length(fields)) stop("Cannot disambiguate multiple review configurations")
    keep <- rep(TRUE, nrow(m))
    for (field in fields) keep <- keep & clean(m[[field]]) == clean(row[[field]])
    m <- m[keep, , drop = FALSE]
    if (!nrow(m)) stop("No metadata rows match this review configuration")
  } else if (length(fields) && nrow(unique(m[fields])) > 1L) stop("Metadata contains multiple configurations; split review rows first")
  m
}

sf_unmatched_splices <- function(row) {
  raw <- as.character(unlist(row[c("splice_1_nm", "splice_2_nm")], use.names = FALSE))
  present <- !is.na(raw) & nzchar(trimws(raw))
  if (!any(present)) stop("Overlapping native wavelengths with matching=FALSE require confirmed splice columns for band selection only")
  if (!present[1]) stop("Enter splice_1_nm before splice_2_nm")
  splice <- suppressWarnings(as.numeric(raw[present]))
  if (any(!is.finite(splice)) || any(splice <= 0) || any(diff(splice) <= 0)) stop("Invalid confirmed splice values for overlap selection")
  splice
}

sf_bind_metadata <- function(items) {
  if (!length(items)) return(data.frame())
  columns <- unique(unlist(lapply(items, names)))
  do.call(rbind, lapply(items, function(x) {
    for (n in setdiff(columns, names(x))) x[[n]] <- rep(NA_character_, nrow(x))
    x[, columns, drop = FALSE]
  }))
}

sf_attach_metadata <- function(m, row, original_columns, provenance) {
  # Original folder metadata comes first, with names and values unchanged.
  # Same-named original review fields are kept only in the original metadata;
  # the full review row is independently preserved in the run snapshot.
  added <- setdiff(names(row), names(m))
  for (n in added) {
    destination <- if (n == "n_measurements") "review_n_measurements" else n
    if (destination %in% names(m)) stop("Metadata column collision: ", destination)
    m[[destination]] <- rep(row[[n]], nrow(m))
  }
  for (n in names(provenance)) {
    if (n %in% original_columns || n %in% added) stop("Metadata uses reserved processing column: ", n)
    if (length(provenance[[n]]) != nrow(m)) stop("Processing metadata does not align with spectra")
    m[[n]] <- provenance[[n]]
  }
  m
}
