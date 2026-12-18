# Load the analysis-ready reflectance and vector-normalized scans.
source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")
data <- read_analysis_data()

question <- if (exists("agreement_question", mode = "function")) {
  agreement_question(5)
} else {
  "Do some instrument models have greater within-machine variability?"
}
line_note <- paste(
  "Thin: repeat-scan relative SD (one line per dataset).",
  "Thick: mean of dataset curves (one line per instrument/optic configuration).",
  sep = "\n"
)

# Compute dataset curves and average them within each instrument and optic.
make_report <- function(data) {
  profiles <- machine_profiles(data, statistic = "relative_sd")
  do.call(rbind, lapply(profiles, function(d) {
    groups <- split(d, interaction(d$model, d$optic, drop = TRUE))
    averages <- do.call(rbind, lapply(groups, model_profiles, "mean", "model"))
    rbind(d, averages)
  }))
}

# Write the existing all-material report using the repository's plotting styles.
report <- make_report(data)
write_profile_report(
  report, "05_internal_consistency", "Instrument/optic configuration",
  c(reflectance = "Relative SD (%)", vn = "Relative SD (%)"),
  legend_note = "Thin = dataset | Thick = configuration mean",
  page_heading = c("How does repeat-scan variability differ among machines and models?", "Relative SD of individual scans within datasets, averaged by instrument and optic.")
)

# Select the primary optics and define the legend order for the focal figure.
setup_key <- function(model, optic) {
  clean <- function(x) gsub("[^a-z0-9]", "", tolower(x))
  model <- sub("^(asd|svc|spectralevolution|se)", "", clean(model))
  paste(model, sub("^lcrppro", "", clean(optic)), sep = "/")
}
groups <- data.frame(
  model = c("ASD FieldSpec 4", "ASD LabSpec Pro", "All ASD", "SE NaturaSpec",
            "SE NaturaSpec Ultra", "SE RS-3500", "All SE", "SVC HR-1024i"),
  optic = c("contact probe", "contact probe", "", "surface probe",
            "surface probe", "leaf clip", "", "LC-RP Pro, large spot"),
  family = c("ASD", "ASD", "ASD", "SE", "SE", "SE", "SE", "SVC"),
  color = c("#E24485", "#C00091", "#7A004D", "#208521",
            "#8C3D86", "#D68500", "#145740", "#D64B35")
)
pooled <- groups$optic == ""
primary <- groups[!pooled, ]
materials <- c("pnt3", "pnt1", "pap11", "magmac-ad", "tvk")

# Include all retained datasets matching the six model/optic combinations.
focus <- data
index <- match(setup_key(data$info$model, data$info$optic),
               setup_key(primary$model, primary$optic))
focus$primary <- !is.na(index) & data$info$material %in% materials
if (!any(focus$primary)) {
  stop("No scans match the primary instrument/optic combinations.")
}
rows <- which(focus$primary)
focus$info$model[rows] <- primary$model[index[rows]]
focus$info$optic[rows] <- primary$optic[index[rows]]
focal_report <- do.call(rbind, machine_profiles(focus, statistic = "relative_sd"))
focal_report <- focal_report[is.finite(focal_report$value), ]

# Assign constituent models to each legend entry and count usable dataset curves.
members <- lapply(seq_len(nrow(groups)), function(i) {
  if (pooled[i]) primary$model[primary$family == groups$family[i]] else groups$model[i]
})
groups$n <- vapply(members, function(models) {
  length(unique(focal_report$setup[focal_report$model %in% models]))
}, integer(1))
groups$lty <- ifelse(pooled, 2, 1)
focal_note <- paste(
  "Thin: repeat-scan relative SD (one line per dataset).",
  "Thick: mean across datasets (one line per instrument/optic configuration or manufacturer).",
  sep = "\n"
)

# Draw a 2 x 5 panel figure with an independent, zero-based y-axis in each panel.
write_focal_figure <- function(path) {
  pdf(path, width = 17, height = 7.5, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  layout(rbind(c(1:5, 11), c(6:10, 11)), widths = c(rep(1, 5), 1.25))
  par(oma = c(0.25, 1.45, 6, 0.25), mgp = c(2.2, 0.7, 0), tcl = -0.25)

  for (scale in c("reflectance", "vn")) {
    for (material in materials) {
      panel <- focal_report[focal_report$material == material &
                              focal_report$scale == scale, ]
      finite <- panel$value[is.finite(panel$value)]
      upper <- if (length(finite) && max(finite) > 0) max(finite) else 1
      par(mar = c(3.5, 3.5, 2, 0.65))
      plot(NA_real_, xlim = range(workflow_bands), ylim = c(0, upper * 1.04),
           xlab = "Wavelength (nm)", ylab = "Relative SD (%)",
           main = material, cex.main = 1, cex.lab = 0.83, cex.axis = 0.77,
           xaxs = "i", yaxs = "i", las = 1)
      if (material == materials[1]) {
        row_label <- if (scale == "reflectance") "Reflectance" else "Vector normalized (L2)"
        mtext(row_label, side = 2, line = 3.45, font = 2, cex = 0.95)
      }
      if (!length(finite)) {
        text(mean(workflow_bands), upper / 2, "Insufficient repeat scans", cex = 0.71)
      }
      # Draw individual curves first. A singleton is shown in full color.
      for (model in primary$model) {
        curves <- split(panel[panel$model == model, ], panel$setup[panel$model == model])
        color <- primary$color[primary$model == model]
        for (z in curves) {
          z <- z[order(z$wavelength_nm), ]
          lines(z$wavelength_nm, z$value,
                col = if (length(curves) == 1L) color else adjustcolor(color, 0.40),
                lwd = 0.75)
        }
      }

      # Average dataset curves at each wavelength. Dashed curves pool by manufacturer.
      for (i in seq_len(nrow(groups))) {
        z <- panel[panel$model %in% members[[i]], ]
        n <- length(unique(z$setup))
        if (!n || (n == 1L && !pooled[i])) next
        mean_curve <- tapply(z$value, factor(z$wavelength_nm, levels = workflow_bands), mean)
        lines(workflow_bands, as.numeric(mean_curve), col = groups$color[i],
              lty = groups$lty[i], lwd = if (n == 1L) 0.75 else 2)
      }
    }
  }

  # Label the plotted data and explain how the curves were calculated.
  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, nrow(groups) + 1),
              xaxs = "i", yaxs = "i")
  for (i in seq_len(nrow(groups))) {
    y <- nrow(groups) + 1 - i
    if (groups$n[i] > 0L) {
      segments(0.04, y, 0.16, y, col = groups$color[i],
               lty = groups$lty[i], lwd = if (groups$n[i] == 1L) 0.75 else 2)
    }
    text(0.20, y, sprintf("%s (N=%d)", groups$model[i], groups$n[i]),
         adj = c(0, 0.5), cex = 0.95, font = 2)
    if (nzchar(groups$optic[i])) {
      text(0.20, y - 0.32, groups$optic[i],
           adj = c(0, 0.5), cex = 0.82)
    }
  }
  mtext("How does repeat-scan variability differ among machines and models?",
        side = 3, outer = TRUE, line = 4.25, font = 2, cex = 1.15)
  mtext("Relative SD of individual scans within datasets, averaged by instrument and optic.",
        side = 3, outer = TRUE, line = 2.55, cex = 0.86)
  mtext("Thin solid: individual dataset | Thick solid: configuration average | Dashed: manufacturer average",
        side = 3, outer = TRUE, line = 1.05, cex = 0.80)
}

# Save the focal PDF and remind users to verify the dataset groupings.
focal_output <- file.path(agreement_root, "05_internal_consistency_primary_optics.pdf")
write_focal_figure(focal_output)
message("Double-check instrument_standard, optic_standard, and the excluded ",
        "dataset list against the output to ensure datasets are grouped correctly.")
message("Wrote ", focal_output)
