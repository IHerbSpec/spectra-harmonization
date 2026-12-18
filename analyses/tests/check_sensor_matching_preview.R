# Base-R checks; native matching still needs a run with your spectrolab/data.
# Run from repository root:
#   source("analyses/tests/check_sensor_matching_preview.R")
local({
  old <- options(iherbspec.preview.autorun = FALSE)
  on.exit(options(old), add = TRUE)
  e <- new.env(parent = globalenv())
  sys.source("analyses/auxiliary/05_sensor_matching_preview.R", envir = e)
  row <- data.frame(apply_sensor_matching = " TRUE ", splice_1_nm = "1001", splice_2_nm = "1801",
    window_1_nm = "5", window_2_nm = "5", fixed_sensor = "2")
  settings <- e$preview_settings(row)
  stopifnot(identical(settings$splice, c(1001, 1801)), identical(settings$windows, c(5, 5)), settings$fixed == 2L)
  stopifnot(e$preview_flag(NA_character_) == "REVIEW", e$preview_flag("false") == "FALSE")
  bad <- row; bad$splice_2_nm <- "900"
  stopifnot(inherits(tryCatch(e$preview_settings(bad), error = identity), "error"))
  bad <- row; bad$fixed_sensor <- "1"
  stopifnot(inherits(tryCatch(e$preview_settings(bad), error = identity), "error"))
  bad <- row; bad$window_1_nm <- ""
  stopifnot(inherits(tryCatch(e$preview_settings(bad), error = identity), "error"))
  mono <- 400:2400
  stopifnot(identical(e$preview_splice_indices(mono, c(1001, 1801)), seq_along(mono)))
  overlap <- c(400:1010, 970:1910, 1850:2400)
  ii <- e$preview_splice_indices(overlap, c(985, 1900))
  expected <- c(which(seq_along(overlap) <= 611 & overlap < 985),
    which(seq_along(overlap) > 611 & seq_along(overlap) <= 1552 & overlap >= 985 & overlap < 1900),
    which(seq_along(overlap) > 1552 & overlap >= 1900))
  stopifnot(identical(ii, as.integer(expected)), all(diff(overlap[ii]) > 0), anyDuplicated(ii) == 0L)
  x <- rbind(as.numeric(mono >= 1001), 2 * as.numeric(mono >= 1001))
  stopifnot(identical(e$preview_local_jump(mono, x, 1001, 5), c(1, 2)))
  flat <- matrix(0.5, 1, length(mono))
  stopifnot(e$preview_local_jump(mono, flat, 1001, 5) == 0)
  stopifnot(inherits(tryCatch(e$preview_local_jump(mono, flat, 1001, 0.1), error = identity), "error"))
  # Narrow windows on coarse native grids use the same endpoint fallback as
  # spectrolab rather than preventing SVC preview generation.
  coarse <- c(1888, 1891, 1894, 1897, 1900, 1903)
  picks <- e$preview_window_bands(coarse, 1896, 1, allow_nearest = TRUE)
  stopifnot(picks$used_nearest, identical(picks$left, 3L), identical(picks$right, 4L))
  xc <- matrix(c(0.4, 0.4, 0.4, 0.5, 0.5, 0.5), 1)
  stopifnot(abs(e$preview_local_jump(coarse, xc, 1896, 1, allow_nearest = TRUE) - 0.1) < 1e-12)
  # A misplaced boundary cannot remove a real jump at 1001: matching at 998
  # leaves the physical discontinuity within the assigned right segment.
  step <- matrix(ifelse(mono < 1001, 0.4, 0.5), 1)
  stopifnot(abs(e$preview_local_jump(mono, step, 1001, 1) - 0.1) < 1e-12,
    e$preview_local_jump(mono, step, 998, 1) == 0)
  unchanged <- e$preview_match_grid(list(list(w = mono, x = rep(0.5, length(mono)), id = "a")), list(flag = "FALSE"))
  stopifnot(identical(unchanged$after, unchanged$baseline), identical(unchanged$w, mono))
  message("Sensor-preview helper checks passed. Native matching and figures require a real-data run.")
})
