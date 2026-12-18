source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")
source("analyses/auxiliary/preprocessing.R")

# Process the excluded MO contact run separately using its reviewed settings.
read_mo_contact <- function() {
  folder <- "SHARE-kit14_MO_NaturaSpec-2-contact"
  review <- workflow_csv(review_path)
  review <- review[review$source_folder == folder, , drop = FALSE]
  if (nrow(review) != 1L || !dir.exists(file.path(shared_root, folder))) {
    stop("Expected one review row and an input folder for ", folder)
  }

  selected_review <- tempfile(fileext = ".csv")
  on.exit(unlink(selected_review), add = TRUE)
  write.csv(review, selected_review, row.names = FALSE, na = "")
  processor <- workflow_load_detector("06_preprocess_shared_folders.R")
  run <- processor$preprocess_shared_folders(
    review_file = selected_review,
    data_root = shared_root,
    output_root = file.path(qc_root, "optic-repeatability")
  )

  d <- workflow_csv(run$master_csv)
  bands <- as.character(workflow_bands)
  x <- as.matrix(as.data.frame(lapply(d[bands], as.numeric)))
  list(
    info = data.frame(
      setup = paste(d$dataset_id, d$configurationId, sep = " / "),
      kit = d$kitNumber,
      material = tolower(trimws(d$targetClass)),
      model = d$instrument_standard,
      optic = d$optic_standard
    ),
    x = list(reflectance = x, vn = vector_normalize(x)$spectra)
  )
}

# Combine the retained masters and exploratory MO contact spectra in memory.
main <- read_analysis_data()
contact <- read_mo_contact()
keep <- !main$info$setup %in% contact$info$setup
data <- list(
  info = rbind(main$info[keep, ], contact$info),
  x = Map(function(a, b) rbind(a[keep, , drop = FALSE], b), main$x, contact$x)
)

leaves <- c("magmac-ab", "magmac-ad", "phymac-ab", "phymac-ad",
            "ravmad-ab", "ravmad-ad")
homogeneous <- c("pnt1", "tcw", "pnt2", "pap11")

# Use one row per SVC site and kit with both large- and small-spot data.
folder <- sub(" / .*$", "", data$info$setup)
site <- toupper(sub("^share2?-kit[0-9]+[_-]([^_-]+).*$", "\\1",
                    folder, ignore.case = TRUE))
site[site == "HUH"] <- "HU"
data$info$setup <- paste(data$info$setup, data$info$kit, sep = "\t")
setup <- unique(data.frame(data$info[c("setup", "kit", "model", "optic")], site))

clean <- function(x) gsub("[^a-z0-9]", "", tolower(x))
model <- sub("^(svc|spectralevolution|se)", "", clean(setup$model))
optic <- sub("^lcrppro", "", clean(setup$optic))
optic[optic == "contactprobe"] <- "contactminiprobe"
site_kit <- paste0(setup$site, " | kit ", setup$kit)
setup$row <- NA_character_

svc <- model == "hr1024i" &
  optic %in% c("largespot", "smallspot", "verysmallspot")
for (i in split(which(svc), site_kit[svc])) {
  if (all(c("largespot", "smallspot") %in% optic[i])) {
    setup$row[i] <- paste("SVC", site_kit[i])
  }
}
mo <- model == "naturaspec" & setup$site == "MO" &
  optic %in% c("surfaceprobe", "contactminiprobe")
setup$row[mo] <- "MO NaturaSpec"

rows <- sort(unique(setup$row[!is.na(setup$row)]))
rows <- c(grep("^SVC TAES", rows, value = TRUE),
          rows[!grepl("^SVC TAES|^MO NaturaSpec$", rows)],
          intersect("MO NaturaSpec", rows))
if (!length(rows)) stop("No eligible site–kit comparison found.")

# Calculate within-kit relative SD using the Step 05 function.
use <- which(data$info$setup %in% setup$setup[!is.na(setup$row)] &
             data$info$material %in% c(leaves, homogeneous))
if (!length(use)) stop("No scans found for the requested materials.")
data$info <- data$info[use, , drop = FALSE]
data$x <- lapply(data$x, function(x) x[use, , drop = FALSE])
profiles <- machine_profiles(data, primary = FALSE, statistic = "relative_sd")

keys <- c("largespot", "smallspot", "verysmallspot",
          "surfaceprobe", "contactminiprobe")
colors <- setNames(instrument_color(
  c(rep("SVC HR-1024i", 3), rep("SE NaturaSpec", 2)), keys
), keys)
types <- setNames(c(1, 2, 3, 1, 2), keys)
labels <- c("SVC large", "SVC small", "SVC very small", "MO surface",
            "MO contact (excluded from main analysis)")
shown <- keys %in% optic[!is.na(setup$row)]

# Draw two pages with a shared y-axis down each material column.
draw <- function(materials, filename, title) {
  path <- file.path(agreement_root, filename)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  k <- length(materials)
  n <- length(rows)
  pdf(path, width = max(13, 3 * k), height = max(8, 2.3 * n + 1.4),
      useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  layout(rbind(matrix(seq_len(k * n), ncol = k, byrow = TRUE),
               rep(k * n + 1L, k)), heights = c(rep(1, n), 0.7))
  par(oma = c(0, 2, 4, 0))

  for (p in profiles) {
    scale <- unique(p$scale)
    j <- match(p$setup, setup$setup)
    p$row <- setup$row[j]
    p$optic <- optic[j]

    for (row in rows) {
      for (material in materials) {
        z <- p[p$row %in% row & p$material == material, ]
        values <- p$value[p$material == material & is.finite(p$value)]
        upper <- if (length(values)) 1.05 * max(c(0.01, values)) else 1

        par(mar = c(3.2, 3.6, 1.7, 0.6), mgp = c(1.9, 0.6, 0))
        plot(NA_real_, xlim = range(workflow_bands), ylim = c(0, upper),
             xlab = if (row == tail(rows, 1)) "Wavelength (nm)" else "",
             ylab = "Relative SD (%)",
             main = if (row == rows[1]) toupper(material) else "",
             las = 1, cex.axis = 0.76, cex.lab = 0.76)

        if (material == materials[1]) {
          mtext(row, side = 2, line = 4.1, font = 2, cex = 0.78)
        }
        for (curve in split(z, z$setup)) {
          curve <- curve[order(curve$wavelength_nm), ]
          key <- curve$optic[1]
          lines(curve$wavelength_nm, curve$value,
                col = colors[[key]], lty = types[[key]], lwd = 1.6)
        }
        if (!any(is.finite(z$value))) {
          text(mean(workflow_bands), upper / 2, "Insufficient repeats", cex = 0.72)
        }
      }
    }

    par(mar = rep(0, 4))
    plot.new()
    legend("center", labels[shown], col = colors[shown], lty = types[shown],
           lwd = 1.6, ncol = 2, bty = "n", cex = 1.14, y.intersp = 1.18)
    mtext(title, side = 3, outer = TRUE, line = 2.45, font = 2, cex = 1.2)
    mtext(if (scale == "reflectance") "Reflectance" else "Vector normalized (L2)",
          side = 3, outer = TRUE, line = 1.05, cex = 0.95)
  }
  message("Wrote ", path)
}

draw(homogeneous, "05b_homogeneous_optic_repeatability.pdf",
     "Measurement variability with different optical setups across homogeneous materials")
draw(leaves, "05b_leaf_optic_repeatability.pdf",
     "Measurement variability with different optical setups across leaves")
