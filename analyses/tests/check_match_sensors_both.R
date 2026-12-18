# Run from repository root: source("analyses/tests/check_match_sensors_both.R")
local({
  env <- new.env(parent = baseenv())
  sys.source("analyses/auxiliary/match_sensors_both.R", envir = env)
  # A small fixture executes the SAME branch and application-loop structure.
  # It verifies overlap, no-overlap, one-factor behavior, and copy isolation.
  fixture <- function(overlap = TRUE, n_factors = 2L) {
    y <- list(overlap = if (overlap) 1 else NA)
    factor_mat <- as.list(seq_len(n_factors))
    result <- integer()
    if (is.na(y$overlap) | length(factor_mat) == 1) {
      iter = seq_along(factor_mat)
    } else {
      iter = 1
    }
    for (i in iter) result <- c(result, as.integer(i))
    result
  }
  before <- body(fixture)
  patched <- env$make_match_sensors_both(fixture)
  stopifnot(identical(fixture(TRUE, 2L), 1L),
    identical(patched(TRUE, 2L), c(1L, 2L)),
    identical(patched(FALSE, 2L), fixture(FALSE, 2L)),
    identical(patched(TRUE, 1L), fixture(TRUE, 1L)),
    identical(body(fixture), before),
    identical(environment(patched), environment(fixture)))
  different <- function(x) x
  stopifnot(inherits(tryCatch(env$make_match_sensors_both(different), error = identity), "error"))
  if (!requireNamespace("spectrolab", quietly = TRUE)) stop("Fixture checks passed; install spectrolab to complete the numerical matching check")
  original <- utils::getS3method("match_sensors", "spectra", envir = asNamespace("spectrolab"))
  original_body <- body(original)
  method <- env$make_match_sensors_both(original)
  # Three detector ranges with overlap and deliberately different levels.
  w <- c(400:1010, seq(970.2, 1910.2, by = 1), seq(1850.4, 2400.4, by = 1))
  value <- c(rep(0.4, 611), rep(0.5, 941), rep(0.3, 551))
  raw <- rbind(scan_a = value, scan_b = value * 1.1, scan_c = value * 0.9)
  obj <- spectrolab::spectra(value = raw, bands = w, names = rownames(raw))
  old <- original(obj, splice_at = c(985, 1900), fixed_sensor = 2, interpolate_wvl = c(5, 5))
  new <- method(obj, splice_at = c(985, 1900), fixed_sensor = 2, interpolate_wvl = c(5, 5))
  wo <- as.numeric(spectrolab::bands(old)); wn <- as.numeric(spectrolab::bands(new))
  a <- as.matrix(old); b <- as.matrix(new)
  stopifnot(identical(wo, wn), all(is.finite(b)))
  middle <- wn > 985 & wn < 1900.3
  stopifnot(max(abs(a[, middle, drop = FALSE] - b[, middle, drop = FALSE])) < 1e-12)
  third <- which(wn >= 1900.3)
  first <- which(wn < 985)
  stopifnot(max(abs(b[, third, drop = FALSE] - a[, third, drop = FALSE])) > 0.01,
    max(abs(b[, first, drop = FALSE] - a[, first, drop = FALSE])) < 1e-12)
  # Check that the beginning of detector 3 meets the fixed middle-detector level.
  expected <- c(0.5, 0.55, 0.45)
  stopifnot(max(abs(b[, third[1]] - expected)) < 1e-10)
  registered <- utils::getS3method("match_sensors", "spectra", envir = asNamespace("spectrolab"))
  stopifnot(identical(body(registered), original_body))
  # On monotonic ASD-style data, the existing implementation already applies
  # both factors; the local copy should be numerically identical.
  wm <- 400:2400
  vm <- ifelse(wm < 1001, 0.4, ifelse(wm < 1801, 0.5, 0.3))
  xm <- rbind(scan_a = vm, scan_b = vm * 1.1, scan_c = vm * 0.9)
  om <- spectrolab::spectra(value = xm, bands = wm, names = rownames(xm))
  am <- original(om, splice_at = c(1001, 1801), fixed_sensor = 2, interpolate_wvl = c(5, 5))
  bm <- method(om, splice_at = c(1001, 1801), fixed_sensor = 2, interpolate_wvl = c(5, 5))
  stopifnot(max(abs(as.matrix(am) - as.matrix(bm))) < 1e-12)
  message("PASS: both overlapping-detector factors applied; middle detector fixed; no-overlap behavior unchanged; installed method untouched")
})
