# Run from repository root:
#   source("analyses/tests/check_shared_folder_preprocessing.R")
local({
  old <- options(iherbspec.preprocess.autorun = FALSE)
  on.exit(options(old), add = TRUE)
  e <- new.env(parent = globalenv())
  sys.source("analyses/auxiliary/shared_folder_preprocessing.R", envir = e)
  sys.source("analyses/auxiliary/06_preprocess_shared_folders.R", envir = e)
  w <- seq(390, 2410, 1); target <- seq(400, 2400, 5)
  y <- e$sf_resample(matrix(0.4, 2, length(w)), w)
  stopifnot(identical(dim(y), c(2L, 401L)), max(abs(y - 0.4)) < 1e-12,
    identical(colnames(y), as.character(target)))
  width <- 12; sigma <- 5 / (2 * sqrt(2 * log(2)))
  feature <- matrix(exp(-0.5 * ((w - 1500) / width)^2), 1)
  expected <- width / sqrt(width^2 + sigma^2) * exp(-0.5 * ((target - 1500) / sqrt(width^2 + sigma^2))^2)
  stopifnot(max(abs(e$sf_resample(feature, w) - expected)) < 1e-10)
  fails <- function(expr) inherits(tryCatch({force(expr); NULL}, error = identity), "error")
  stopifnot(fails(e$sf_resample(matrix(0.4, 1, 2001), 400:2400)),
    fails(e$sf_resample(matrix(0.4, 1, length(w) - 10L), w[-(500:509)])))
  original <- data.frame(fullFilename = c("b", "a"), operator = c("second", "first"), stringsAsFactors = FALSE)
  row <- data.frame(instrument_standard = "HR-1024i", optic_standard = "LC-RP Pro, small spot", n_measurements = "2")
  added <- e$sf_attach_metadata(original, row, names(original), list(sample_key = c("ds::b", "ds::a")))
  stopifnot(identical(added[names(original)], original), identical(added$operator, c("second", "first")),
    all(added$optic_standard == "LC-RP Pro, small spot"), all(added$review_n_measurements == "2"))
  combined <- e$sf_bind_metadata(list(data.frame(a = "1", b = "2"), data.frame(a = "3", c = "4")))
  stopifnot(identical(names(combined), c("a", "b", "c")), is.na(combined$b[2]), combined$c[2] == "4")
  if (!requireNamespace("spectrolab", quietly = TRUE)) stop("Pure helper checks passed; install spectrolab to run the end-to-end test")
  tmp <- tempfile("iherbspec-preprocess-test-"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  data_root <- file.path(tmp, "shared"); dir.create(data_root)
  for (dataset in c("ds_a", "ds_b")) {
    folder <- file.path(data_root, dataset); dir.create(folder)
    for (scan in c("first", "second")) {
      multiplier <- if (scan == "first") 1 else 2
      signal <- if (dataset == "ds_a") rep(0.2 * multiplier, length(w)) else
        ifelse(w < 1001, 0.2, ifelse(w < 1801, 0.3, 0.25)) * multiplier
      # Minimal SVC ASCII fixture: the reader uses col 1 and col 4 / 100.
      path <- file.path(folder, paste0(scan, ".sig"))
      writeLines("data=", path)
      write.table(cbind(w, 0, 0, signal * 100), path, append = TRUE, row.names = FALSE, col.names = FALSE, quote = FALSE)
    }
    metadata <- data.frame(fullFilename = c("second.sig", "first.sig"), originalFilename = c("second.sig", "first.sig"),
      targetClass = "pnt1", kitNumber = "01", instrumentModel = "synthetic", opticalSetupDescription = "synthetic",
      operator = c("second_operator", "first_operator"), extra_metadata = "0007", stringsAsFactors = FALSE)
    write.csv(metadata, file.path(folder, "metadata-test.csv"), row.names = FALSE)
  }
  review <- data.frame(source_folder = c("ds_a", "ds_b"), metadata_file = "metadata-test.csv",
    instrumentModel = "synthetic", opticalSetupDescription = "synthetic", instrument_standard = "synthetic",
    optic_standard = c("surface probe - WR correction", "contact probe"), apply_sensor_matching = c("FALSE", "TRUE"),
    splice_1_nm = c("", "1001"), splice_2_nm = c("", "1801"), window_1_nm = "5", window_2_nm = "5", fixed_sensor = "2")
  review_path <- file.path(tmp, "review.csv"); write.csv(review, review_path, row.names = FALSE)
  sources <- c(review_path, list.files(data_root, full.names = TRUE, recursive = TRUE))
  hashes <- tools::md5sum(sources)
  result <- e$preprocess_shared_folders(review_path, data_root, file.path(tmp, "outputs"))
  master <- read.csv(result$master_csv, check.names = FALSE, colClasses = "character")
  stopifnot(nrow(master) == 4L, identical(tail(names(master), 401), as.character(target)),
    identical(master$fullFilename, rep(c("first.sig", "second.sig"), 2)),
    identical(master$operator, rep(c("first_operator", "second_operator"), 2)),
    all(master$extra_metadata == "0007"), all(master$kitNumber == "01"),
    all(master$optic_standard[master$source_folder == "ds_a"] == "surface probe - WR correction"),
    all(master$sensor_matching_applied[master$source_folder == "ds_a"] == "FALSE"),
    all(master$sensor_matching_applied[master$source_folder == "ds_b"] == "TRUE"),
    abs(as.numeric(master[["1000"]][1]) - 0.2) < 1e-12,
    abs(as.numeric(master[["1000"]][2]) - 0.4) < 1e-12,
    identical(unname(tools::md5sum(sources)), unname(hashes)))
  # A missing metadata-listed input must block the standard master export.
  unlink(file.path(data_root, "ds_a/first.sig"))
  blocked_root <- file.path(tmp, "blocked")
  stopifnot(fails(e$preprocess_shared_folders(review_path, data_root, blocked_root)),
    !length(list.files(blocked_root, pattern = "^master_spectra.*[.]csv$", recursive = TRUE)))
  message("PASS: numerical resampling, preserved metadata/categories, all-scan end-to-end run, original-file integrity, and blocked incomplete export")
})
