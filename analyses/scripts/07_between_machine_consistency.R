# Compare between-machine CV of median spectra against average within-machine CV.
source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")
data <- read_analysis_data()
centers <- machine_profiles(data, statistic = "median")
within <- machine_profiles(data, statistic = "relative_sd")

report <- do.call(rbind, Map(function(a, b) {
  rbind(model_profiles(a, "relative_sd", "between"), model_profiles(b, "mean", "within"))
}, centers, within))

# Export paired panels with solid between-machine and dashed within-machine curves.
# Require two dataset medians for each standalone comparison.
comparison_key <- function(d) {
  paste(d$scale, d$material, d$model, d$optic, sep = "\t")
}
median_rows <- do.call(rbind, centers)
dataset_keys <- unique(median_rows[c("scale", "material", "model", "optic", "setup")])
counts <- table(comparison_key(dataset_keys))
eligible <- names(counts[counts >= 2L])
report <- report[comparison_key(report) %in% eligible, , drop = FALSE]

write_profile_report(
  report, "07_between_machine_consistency", "Instrument/optic configuration",
  c(reflectance = "Relative SD (%)", vn = "Relative SD (%)"),
  legend_note = "Solid = across medians | Short dash = average within machines",
  page_heading = c("How much do median spectra vary across machines?", "Relative SD across machines calculated from one median spectrum per dataset.")
)

# Write the focused five-material Step 07 figure.
write_focused_step07 <- function(report, path) {
  materials <- c("pnt3", "pnt1", "pap11", "magmac-ad", "tvk")
  style <- data.frame(
    model = c("ASD FieldSpec 4", "ASD LabSpec Pro", "All ASD", "SE NaturaSpec",
              "SE NaturaSpec Ultra", "SE RS-3500", "All SE", "SVC HR-1024i"),
    optic = c("contact probe", "contact probe", "", "surface probe",
              "surface probe", "leaf clip", "", "LC-RP Pro, large spot"),
    family = c("ASD", "ASD", "ASD", "SE", "SE", "SE", "SE", "SVC"),
    color = c("#E24485", "#C00091", "#7A004D", "#208521",
              "#8C3D86", "#D68500", "#145740", "#D64B35")
  )
  key <- function(d) {
    clean <- function(x) gsub("[^a-z0-9]", "", tolower(x))
    paste(sub("^(asd|svc|spectralevolution|se)", "", clean(d$model)),
          sub("^lcrppro", "", clean(d$optic)), sep = "/")
  }
  style$key <- key(style)
  pooled <- style$optic == ""
  members <- lapply(seq_len(nrow(style)), function(i) {
    if (pooled[i]) style$key[!pooled & style$family == style$family[i]] else style$key[i]
  })

  # Use the same primary-optic medians as Step 07 for each manufacturer pool.
  focal_centers <- lapply(centers, function(d) d[d$material %in% materials, ])
  median_rows <- do.call(rbind, focal_centers)
  style$n <- vapply(members, function(keys) {
    length(unique(median_rows$setup[key(median_rows) %in% keys &
                                     is.finite(median_rows$value)]))
  }, integer(1))
  pooled_curves <- do.call(rbind, lapply(focal_centers, function(d) {
    do.call(rbind, lapply(which(pooled), function(i) {
      z <- d[key(d) %in% members[[i]], ]
      if (!nrow(z)) return(NULL)
      z$model <- style$model[i]
      z$optic <- ""
      model_profiles(z, "relative_sd", "pooled")
    }))
  }))

  focal <- report[report$material %in% materials & key(report) %in% style$key, ]
  focal <- rbind(focal, pooled_curves)
  focal <- focal[is.finite(focal$value), ]
  palette <- setNames(style$color, style$key)
  question <- if (exists("agreement_question", mode = "function")) {
    agreement_question(7)
  } else {
    "How much do machines of the same model differ?"
  }

  pdf(path, width = 17, height = 7.5, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  layout(rbind(c(1:5, 11), c(6:10, 11)), widths = c(rep(1, 5), 1.35))
  par(oma = c(0.25, 1.4, 6, 0.25), mgp = c(2.2, 0.7, 0), tcl = -0.25)

  for (scale in c("reflectance", "vn")) {
    for (material in materials) {
      panel <- focal[focal$material == material & focal$scale == scale, ]
      upper <- max(c(1e-8, panel$value))
      if (!nrow(panel)) upper <- 1

      par(mar = c(3.5, 3.5, 2, 0.65))
      plot(NA_real_, xlim = range(workflow_bands), ylim = c(0, upper * 1.04),
           xlab = "Wavelength (nm)", ylab = "Relative SD (%)",
           main = toupper(material), cex.lab = 0.83, cex.axis = 0.77, las = 1)

      if (material == materials[1]) {
        row_label <- if (scale == "reflectance") "Reflectance" else "Vector normalized (L2)"
        mtext(row_label, side = 2, line = 3.45, font = 2, cex = 0.95)
      }
      if (!nrow(panel)) {
        text(mean(workflow_bands), upper / 2, "Insufficient data", cex = 0.75)
      }

      for (kind in c("within", "between", "pooled")) {
        curves <- panel[panel$kind == kind, ]
        for (z in split(curves, key(curves))) {
          z <- z[order(z$wavelength_nm), ]
          i <- match(key(z)[1], style$key)
          lines(z$wavelength_nm, z$value, col = palette[[style$key[i]]],
                lwd = if (style$n[i] == 1L) 0.75 else 2,
                lty = switch(kind, within = 2, between = 1, pooled = 5))
        }
      }
    }
  }

  par(mar = rep(0, 4))
  plot.new()
  shown <- style$key %in% key(focal)
  style <- style[shown, , drop = FALSE]
  pooled <- pooled[shown]
  plot.window(xlim = c(0, 1), ylim = c(0, nrow(style) + 1),
              xaxs = "i", yaxs = "i")
  for (i in seq_len(nrow(style))) {
    y <- nrow(style) + 1 - i
    if (style$n[i] > 0L) {
      segments(0.04, y, 0.16, y, col = style$color[i],
               lty = if (pooled[i]) 5 else if (style$n[i] == 1L) 2 else 1,
               lwd = if (style$n[i] == 1L) 0.75 else 2)
    }
    text(0.20, y, sprintf("%s (N=%d)", style$model[i], style$n[i]),
         adj = c(0, 0.5), cex = 0.95, font = 2)
    if (nzchar(style$optic[i])) {
      text(0.20, y - 0.32, style$optic[i], adj = c(0, 0.5), cex = 0.82)
    }
  }
  mtext("How much do median spectra vary across machines?", side = 3, outer = TRUE, line = 4.4, font = 2, cex = 1.2)
  mtext("Relative SD across machines calculated from one median spectrum per dataset.", side = 3, outer = TRUE, line = 2.7, cex = 0.87)
  mtext("Solid: across medians within a model | Short dash: average within machines | Long dash: across medians within a manufacturer",
        side = 3, outer = TRUE, line = 1.1, cex = 0.88)
}

focused_pdf <- file.path(agreement_root, "07_between_machine_consistency_five_materials.pdf")
write_focused_step07(report, focused_pdf)
message("Wrote ", focused_pdf)
