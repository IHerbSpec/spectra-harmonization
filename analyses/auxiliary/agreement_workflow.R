# Read aligned scans, retain fraction-scale reflectance, and select a common optic per model.
read_analysis_data <- function() {
  raw <- workflow_csv(workflow_master())
  vn <- workflow_csv(workflow_master("vn"))
  bands <- as.character(workflow_bands)
  fields <- c("sample_key", "dataset_id", "kitNumber", "targetClass",
              "configurationId", "instrument_standard", "optic_standard")
  if (!nrow(raw) || !all(c(fields, bands) %in% names(raw)) ||
      !all(c(fields, bands) %in% names(vn)) || anyDuplicated(raw$sample_key) ||
      !identical(raw[fields], vn[fields])) stop("Rebuild the aligned processed CSVs with Step 03.")
  x <- lapply(list(reflectance = raw, vn = vn), function(d) {
    m <- as.matrix(as.data.frame(lapply(d[bands], as.numeric)))
    if (any(!is.finite(m))) stop("Processed spectrum contains nonfinite bands.")
    m
  })
  info <- data.frame(setup = paste(raw$dataset_id, raw$configurationId, sep = " / "),
                     kit = raw$kitNumber, material = tolower(trimws(raw$targetClass)),
                     model = raw$instrument_standard, optic = raw$optic_standard)
  setups <- unique(info[c("setup", "model", "optic")])
  common <- vapply(split(setups, setups$model), function(d) {
    names(sort(table(d$optic), decreasing = TRUE))[1]
  }, "")
  list(info = info, x = x, primary = info$optic == unname(common[info$model]))
}

# Compute machine-level medians, or summarize repeat CVs within each machine and kit.
profile_matrix <- function(a, rows, statistic = c("median", "relative_sd")) {
  statistic <- match.arg(statistic)
  if (statistic == "median") return(apply(a$x, 2, function(b) median(b[rows])))
  by_kit <- split(rows, a$info$kit[rows])
  by_kit <- by_kit[lengths(by_kit) >= 2L]
  if (!length(by_kit)) return(rep(NA_real_, ncol(a$x)))
  curves <- lapply(by_kit, function(i) relative_sd(a$x[i, , drop = FALSE]))
  finite_means(do.call(rbind, curves))
}

# Keep bands with positive signal and make missing summaries explicit.
relative_sd <- function(x) {
  if (nrow(x) < 2L) return(rep(NA_real_, ncol(x)))
  center <- colMeans(x)
  100 * apply(x, 2, sd) / ifelse(center > 1e-8, center, NA_real_)
}
finite_means <- function(x) {
  y <- colMeans(x, na.rm = TRUE)
  replace(y, !is.finite(y), NA_real_)
}

# Build curves plus identifiers for each scale and each machine/material.
machine_profiles <- function(data, primary = TRUE, statistic = "median") {
  info <- data$info
  rows <- if (primary) which(data$primary) else seq_len(nrow(info))
  groups <- split(rows, interaction(info$setup[rows], info$material[rows], drop = TRUE))
  lapply(names(data$x), function(scale) {
    do.call(rbind, lapply(groups, function(i) {
      data.frame(info[i[1], c("setup", "material", "model", "optic")],
                 scale = scale, kind = "machine", wavelength_nm = workflow_bands,
                 value = profile_matrix(list(x = data$x[[scale]], info = info), i, statistic),
                 row.names = NULL)
    }))
  })
}

# Average profiles across machine units, or compute the CV across machine medians.
model_profiles <- function(profiles, statistic = c("mean", "relative_sd"), kind) {
  statistic <- match.arg(statistic)
  do.call(rbind, lapply(split(seq_len(nrow(profiles)),
                             interaction(profiles$model, profiles$material, drop = TRUE)), function(i) {
    z <- profiles[i, ]
    values <- matrix(z$value, ncol = length(workflow_bands), byrow = TRUE)
    y <- if (statistic == "mean") finite_means(values) else relative_sd(values)
    data.frame(setup = z$model[1], material = z$material[1], model = z$model[1],
               optic = z$optic[1], scale = z$scale[1], kind = kind,
               wavelength_nm = workflow_bands, value = y, row.names = NULL)
  }))
}

# Write paired reflectance and normalized panels with instrument-model colors.
write_profile_report <- function(d, stem, title, axes, legend_note = "", question = title,
                                 subtitle = NULL, color_by_optic = FALSE, page_heading = NULL) {
  dir.create(agreement_root, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(agreement_root, stem)
  color_key <- function(z) {
    if (color_by_optic) paste(z$model, z$optic, sep = " / ") else z$model
  }
  write.csv(d, paste0(path, ".csv"), row.names = FALSE, na = "")
  models <- sort(unique(d$model))
  palette <- setNames(hcl.colors(length(models), "Dark 3"), models)
  if (color_by_optic) {
    keys <- sort(unique(color_key(d)))
    palette <- setNames(hcl.colors(length(keys), "Dark 3"), keys)
  }
  # Apply the Step 06 and 07 ASD colors to the all-material reports.
  if (stem %in% c("05_internal_consistency", "07_between_machine_consistency",
                  "internal_consistency", "between_machine_consistency")) {
    model_key <- sub("^asd", "", gsub("[^a-z0-9]", "", tolower(names(palette))))
    palette[model_key == "fieldspec4"] <- "#E24485"
    palette[model_key == "labspecpro"] <- "#C00091"
  }
  pdf(paste0(path, ".pdf"), width = 11, height = 6, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)

  # Allocate a full-width legend beneath each pair of material panels.
  layout(rbind(c(1, 2), c(3, 3)), heights = c(5, 1))
  par(oma = c(0, 0, if (is.null(subtitle)) 2.2 else 3.4, 0))
  if (!is.null(page_heading)) par(oma = c(0, 0, 3.6, 0))
  for (material in agreement_material_order(d$material)) {
    page <- d[d$material == material, ]
    for (scale in c("reflectance", "vn")) {
      a <- page[page$scale == scale, ]
      finite <- a$value[is.finite(a$value)]
      par(mar = c(4, 4.4, 3, 1))
      plot(NA_real_, xlim = range(workflow_bands),
           ylim = if (length(finite)) range(finite) else c(0, 1),
           xlab = "Wavelength (nm)", ylab = axes[[scale]],
           main = paste(toupper(material), if (scale == "vn") "Vector normalized" else "Reflectance"))
      if (!length(finite)) mtext("Insufficient data", side = 3, cex = 0.8)
      for (kind in c("machine", "within", "model", "between")) {
        b <- a[a$kind == kind, ]
        for (z in split(b, interaction(b$model, b$setup, drop = TRUE))) {
          col <- palette[[color_key(z)[1]]]
          if (kind == "machine") col <- adjustcolor(col, 0.55)
          lines(z$wavelength_nm, z$value, col = col, lwd = if (kind == "machine") 0.75 else 2,
                lty = if (kind == "within") 2 else 1)
        }
      }
    }
    par(mar = rep(0, 4))
    plot.new()
    if (!is.null(page_heading)) {
      mtext(page_heading[1], side = 3, outer = TRUE, line = 2.3, font = 2, cex = 1.05)
      mtext(page_heading[2], side = 3, outer = TRUE, line = 1, cex = 0.76)
    }
    mtext(question, side = 3, outer = TRUE,
          line = if (is.null(subtitle)) 0.6 else 1.7, font = 2)
    if (!is.null(subtitle)) {
      mtext(subtitle, side = 3, outer = TRUE, line = 0.4, cex = 0.9)
    }
    model_optics <- unique(page[c("model", "optic")])
    legend_labels <- paste(model_optics$model, model_optics$optic, sep = " / ")
    # Count usable datasets for the Step 06 legend.
    if (identical(stem, "05_internal_consistency")) {
      usable <- page[page$kind == "machine" & is.finite(page$value), ]
      counts <- vapply(seq_len(nrow(model_optics)), function(i) {
        matches <- usable$model == model_optics$model[i] &
          usable$optic == model_optics$optic[i]
        length(unique(usable$setup[matches]))
      }, integer(1))
      legend_labels <- sprintf("%s (N=%d)", legend_labels, counts)
    }
    legend("center", legend_labels,
           col = palette[color_key(model_optics)], lty = 1, lwd = 2, ncol = 3,
           bty = "n", cex = 0.75, title = paste(title, legend_note, sep = "\n"))
  }
}
