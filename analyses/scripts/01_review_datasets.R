# Load common paths and search all submitted .sed files for foreoptic settings.
source("analyses/auxiliary/workflow.R")
folders <- workflow_folders()
sed <- unlist(lapply(folders, workflow_files, pattern = "[.]sed$"), use.names = FALSE)
audit <- unlist(lapply(sed, function(path) {
  header <- readLines(path, n = 80, warn = FALSE)
  lines <- grep("^[[:space:]]*Foreoptic:", header, value = TRUE, ignore.case = TRUE)
  value <- trimws(sub("^[^:]+:", "", lines))
  value <- tolower(gsub("[[:space:]]|[{]dn[}]", "", tolower(value)))
  keep <- !grepl("^none(,none)?$", value)
  if (any(keep)) paste(path, lines[keep], sep = ":")
}), use.names = FALSE)
dir.create("analyses/outputs", recursive = TRUE, showWarnings = FALSE)
writeLines(as.character(audit), "analyses/outputs/foreoptic_not_none.txt")

# Draw one PDF per instrument family, with each family loaded independently.
formats <- c(asd = "[.]asd$", spectral_evolution = "[.]sed$", hr1024i = "[.]sig$")
for (family in names(formats)) {
  if (any(lengths(lapply(folders, workflow_files, pattern = formats[[family]])) > 0L)) {
    sys.source(file.path("analyses/auxiliary", paste0("plot_", family, "_by_material.R")),
               envir = new.env(parent = globalenv()))
  }
}
