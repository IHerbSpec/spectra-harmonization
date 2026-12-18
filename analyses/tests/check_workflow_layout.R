# Check workflow scripts parse and reproducible input paths resolve from the root.
stopifnot(!dir.exists("analyses/R"), !dir.exists("analyses/plotting"),
          length(list.files("analyses/scripts", "[.]R$")) == 9L)
scripts <- list.files("analyses", "[.]R$", recursive = TRUE, full.names = TRUE)
invisible(lapply(c("spectra-files-qc-app.R", scripts), parse))

# Create a synthetic workspace to exercise exclusions and new-configuration review state.
local({
  source("analyses/auxiliary/workflow.R", local = TRUE)
  tmp <- tempfile("iherbspec-layout-")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  shared_root <- file.path(tmp, "submissions")
  qc_root <- file.path(tmp, "qc")
  exclusions_path <- file.path(tmp, "excluded.txt")
  review_path <- file.path(tmp, "review.csv")
  stopifnot(file.copy("analyses/config/instrument_optic_review.csv", review_path))
  kept <- file.path(shared_root, "SHARE-test-retained")
  dropped <- file.path(shared_root, "SHARE-test-excluded")
  dir.create(kept, recursive = TRUE)
  dir.create(dropped)
  writeLines("share-test-excluded # example decision", exclusions_path)
  write.csv(data.frame(fullFilename = "pnt1_0001.sig", targetClass = "pnt1",
                       kitNumber = "01", instrumentModel = "Test Model",
                       opticalSetupDescription = "Test Optic"),
            file.path(kept, "metadata-test.csv"), row.names = FALSE)
  active <- workflow_csv(workflow_review())
  stopifnot(identical(active$source_folder, basename(kept)),
            identical(active$apply_sensor_matching, "REVIEW"),
            identical(active$metadata_file, "metadata-test.csv"))
  active_again <- workflow_csv(workflow_review())
  stopifnot(identical(active, active_again))
})
message("PASS: consolidated scripts parse; exclusions and review defaults behave as expected")
