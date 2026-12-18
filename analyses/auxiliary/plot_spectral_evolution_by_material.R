# Read shared paths and the exclusion list. Run from the repository root.
source("analyses/auxiliary/workflow.R")
root <- shared_root
excluded_datasets <- workflow_exclusions()
output <- file.path(qc_root, "SpectralEvolution_by_material.pdf")
dir.create(qc_root, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(root)) stop("Project folder not found: ", root)

# Identify legacy kit codes and custom target codes in filenames.
kit_materials <- c(
  "fab2", "fab5", "fel2", "fel3", "magmac-ab", "magmac-ad",
  "pap6", "pap11", "phymac-ab", "phymac-ad", "pnt1", "pnt2",
  "pnt3", "pnt4", "ravmad-ab", "ravmad-ad", "tcb", "tcw", "tvk"
)
kit_pattern <- paste0(
  "(?:^|[_.])(?:TC)?(", paste(kit_materials, collapse = "|"), ")(?:WR)?(?=[_.]|$)"
)
target_pattern <- "(?:^|[_.])(TC[A-Z0-9][A-Z0-9-]*)(?=[_.]|$)"

# Assign each scan to a target page, including unclassified filenames.
get_material <- function(path) {
  stem <- tools::file_path_sans_ext(basename(path))
  for (pattern in c(kit_pattern, target_pattern)) {
    hit <- regmatches(stem, regexec(pattern, stem, ignore.case = TRUE, perl = TRUE))[[1L]]
    if (length(hit)) return(toupper(hit[2L]))
  }
  "Unclassified"
}

# Prefer the QC export if present. Otherwise search the dataset folder.
folders <- sort(list.dirs(root, recursive = FALSE, full.names = TRUE))
model_pattern <- "NaturaSpec|RS[-_ ]?3500|SR[-_ ]?3500"
files_by_dataset <- setNames(lapply(folders, function(folder) {
  good <- file.path(folder, "good_files_full_filenames")
  input <- if (dir.exists(good)) good else folder
  list.files(input, pattern = "\\.sed$", ignore.case = TRUE,
             full.names = TRUE, recursive = TRUE)
}), basename(folders))
files_by_dataset <- Filter(length, files_by_dataset)
if (!length(files_by_dataset)) stop("No .sed files found in the Spectral Evolution dataset folders.")

datasets <- names(files_by_dataset)

# Read a native scan and validate wavelength and reflectance values.
read_scan <- function(path, dataset) {
  raw <- readLines(path, warn = FALSE)
  start <- match("Data:", trimws(raw))
  if (is.na(start) || start + 1L >= length(raw)) stop("Missing SED data table")

  header <- trimws(strsplit(raw[start + 1L], "\t", fixed = TRUE)[[1L]])
  header <- tolower(gsub("[[:space:]]+", " ", header))
  wavelength_col <- match("wvl", header)
  reflectance_col <- match("reflect. %", header)
  if (anyNA(c(wavelength_col, reflectance_col))) stop("Missing Wvl or Reflect. % column")

  values <- read.table(text = raw[-seq_len(start + 1L)], header = FALSE, comment.char = "")
  if (ncol(values) != length(header)) stop("Data columns do not match the header")
  wavelength <- values[[wavelength_col]]
  reflectance <- values[[reflectance_col]]
  if (!is.numeric(wavelength) || !is.numeric(reflectance) ||
      length(wavelength) != length(reflectance) || !all(is.finite(wavelength)) ||
      !any(is.finite(reflectance))) {
    stop("Missing usable wavelength or reflectance data")
  }
  reflectance[!is.finite(reflectance)] <- NA_real_
  list(dataset = dataset, material = get_material(path),
       wavelength = wavelength, reflectance_pct = reflectance)
}

# Read scans individually and report unsupported or unreadable files.
scans <- list()
for (dataset in datasets) {
  for (path in files_by_dataset[[dataset]]) {
    scans[[path]] <- tryCatch(read_scan(path, dataset), error = function(e) {
      message("Skipped ", path, " — ", conditionMessage(e))
      NULL
    })
  }
}
if (!length(scans)) stop("No readable Spectral Evolution reflectance scans found.")

# Map retention status to solid and dashed styles and annotate the legend.
dataset_by_scan <- vapply(scans, function(scan) scan$dataset, character(1))
datasets <- datasets[datasets %in% dataset_by_scan]
excluded <- setNames(tolower(datasets) %in% tolower(excluded_datasets), datasets)
source("analyses/auxiliary/instrument_palette.R")
colors <- setNames(instrument_family_colors("SE", length(datasets)), datasets)
# Alternate styles for the initial unfiltered review; show only exclusions dashed thereafter.
line_types <- setNames(if (length(excluded_datasets)) ifelse(excluded, 2, 1) else
                         rep(c(1, 2), length.out = length(datasets)), datasets)
labels <- sub("^SHARE[0-9]*-kit[0-9]+[-_]", "", datasets, ignore.case = TRUE)
labels <- sub(paste0("[-_]((", model_pattern, ").*)$"), " / \\1", labels, ignore.case = TRUE)
labels <- setNames(paste0(labels, ifelse(excluded, " [excluded]", "")), datasets)
pages <- split(scans, vapply(scans, function(scan) scan$material, character(1)))
print(table(dataset_by_scan))

# Write a page for each target, with excluded scans drawn over retained scans.
grDevices::pdf(output, width = 11, height = 8)
tryCatch({
  layout(matrix(1:2, ncol = 1), heights = c(5, 1))

  for (material in names(pages)) {
    page <- pages[[material]]
    groups <- vapply(page, function(scan) scan$dataset, character(1))
    present <- datasets[datasets %in% groups]

    par(mar = c(4.2, 4.5, 3, 1))
    plot(
      NA_real_,
      xlim = range(unlist(lapply(page, function(scan) scan$wavelength)), finite = TRUE),
      ylim = range(unlist(lapply(page, function(scan) scan$reflectance_pct)), finite = TRUE),
      xlab = "Wavelength (nm)", ylab = "Reflectance (%)",
      main = sprintf("%s | %d scans", material, length(page))
    )

    # Draw excluded curves last so their dashes remain visible in overlaps.
    for (i in order(excluded[groups])) {
      scan <- page[[i]]
      lines(scan$wavelength, scan$reflectance_pct, lty = line_types[[scan$dataset]],
            col = grDevices::adjustcolor(colors[[scan$dataset]], alpha.f = 0.65))
    }

    par(mar = rep(0, 4))
    plot.new()
    legend("center", legend = labels[present], col = colors[present],
           lty = line_types[present], lwd = 2, ncol = 2, bty = "n", cex = 0.8)
  }
}, finally = grDevices::dev.off())

message("Saved ", output)
