# Run from repository root: source("analyses/tests/check_sensor_diagnostics.R")
local({
  old <- options(iherbspec.diagnostics.autorun = FALSE)
  on.exit(options(old), add = TRUE)
  env <- new.env(parent = globalenv())
  sys.source("analyses/auxiliary/04_sensor_overlap_diagnostics.R", envir = env)
  original <- data.frame(source_folder = "folder", metadata_file = "metadata.csv",
    instrument_standard = "NaturaSpec", optic_standard = "surface probe - WR correction",
    splice_1_nm = "987.5", stringsAsFactors = FALSE)
  updated <- env$diag_add_settings(original)
  stopifnot(identical(original, updated[names(original)]),
    updated$apply_sensor_matching == "REVIEW", updated$window_1_nm == "5", updated$window_2_nm == "1")
  updated$window_1_nm <- "3"
  stopifnot(env$diag_add_settings(updated)$window_1_nm == "3")
  w <- c(400, 600, 900, 1000, 950, 1100, 1600, 1700, 1650, 1800, 2400)
  segments <- env$diag_segments(w)
  stopifnot(length(segments) == 3L, identical(unlist(segments, use.names = FALSE), seq_along(w)))
  m <- data.frame(fullFilename = c("a", "b", "c", "d"), targetClass = c("pnt1", "pnt1", "tvk", "tvk"),
    measurementIndex = c("10", "2", "0", "1"))
  stopifnot(setequal(env$diag_pick_rows(m, NULL, 1), c(2L, 3L)),
    identical(env$diag_pick_rows(m, "tvk", 1), 3L),
    length(env$diag_pick_rows(m, NULL, Inf)) == 4L)
  hit <- env$diag_find_file(data.frame(fullFilename = "new.sig", originalFilename = "old.sig"), "/folder/old.sig")
  stopifnot(hit$matched_by == "originalFilename")
  bad <- tryCatch(env$diag_find_file(data.frame(fullFilename = "x.sig"), c("/a/x.sig", "/b/x.sig")), error = identity)
  stopifnot(inherits(bad, "error"))
  stopifnot(identical(env$diag_numbers(updated, c("splice_1_nm", "splice_2_nm")), 987.5))
  message("Helper checks passed. Native-file reading and plots still require a real-data run.")
})
