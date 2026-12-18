# Prepare the retained review table, including new submissions marked REVIEW.
source("analyses/auxiliary/workflow.R")
review <- workflow_review()
joins <- file.path(qc_root, "detector-joins")
targets <- c("tcw", "tcb", "pap11", "tvk", "fab2", paste0("pnt", 1:4))

# Plot native detector joins and publish suggestions for manual review.
diagnostics <- workflow_load_detector("04_sensor_overlap_diagnostics.R")
diagnostics$run_sensor_diagnostics(review_file = review, output_root = file.path(joins, "native"),
                                    materials = targets)

# Use confirmed settings to render comparable before-and-after traces.
settings <- workflow_csv(review)
ready <- with(settings, nzchar(instrument_standard) & nzchar(optic_standard) &
                toupper(apply_sensor_matching) %in% c("TRUE", "FALSE"))
if (any(ready)) {
  preview <- workflow_load_detector("05_sensor_matching_preview.R")
  preview_review <- file.path(joins, "preview_settings.csv")
  write.csv(settings[ready, ], preview_review, row.names = FALSE)
  preview$run_sensor_matching_preview(review_file = preview_review, output_root = file.path(joins, "preview"),
                                      materials = targets)
}
if (any(!ready)) message("Complete review settings before previewing: ",
                         paste(unique(settings$source_folder[!ready]), collapse = ", "))
