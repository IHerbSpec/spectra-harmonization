source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")

# Load aligned spectra and identify retained setups, materials, and kits.
data <- read_analysis_data()
info <- data$info
raw <- workflow_csv(workflow_master())
clean <- function(x) gsub("[^a-z0-9]", "", tolower(x))
info$optic_key <- clean(info$optic)
info$model_key <- sub("^(asd|svc|spectralevolution|se)", "", clean(info$model))
info$unit <- rep("", nrow(info))

# Use an explicit instrument unit ID when available. The optional review-table
# column can link different optic submissions from the same physical unit.
if ("instrument_unit_id" %in% names(raw)) {
  info$unit <- trimws(as.character(raw$instrument_unit_id))
}
info$unit[is.na(info$unit)] <- ""
review <- workflow_csv(review_path)
if ("instrument_unit_id" %in% names(review)) {
  review$instrument_unit_id <- trimws(as.character(review$instrument_unit_id))
  review <- unique(review[!is.na(review$instrument_unit_id) &
                            nzchar(review$instrument_unit_id),
                          c("source_folder", "configurationId", "instrument_unit_id")])
  review_key <- paste(review$source_folder, review$configurationId)
  if (anyDuplicated(review_key)) stop("Conflicting instrument_unit_id values in the review table.")
  matched <- match(paste(raw$dataset_id, raw$configurationId), review_key)
  use <- !nzchar(info$unit) & !is.na(matched)
  info$unit[use] <- review$instrument_unit_id[matched[use]]
}

# Select the most common retained optic per model and leave out WR corrections.
retained <- !grepl("white.*ref|wrcorrection|wr$", info$optic_key)
setups <- unique(info[retained, c("setup", "model", "optic_key")])
primary <- vapply(split(setups$optic_key, setups$model), function(x) {
  names(sort(table(x), decreasing = TRUE))[1]
}, character(1))
primary_rows <- which(retained & info$optic_key == unname(primary[info$model]))
by_setup <- function(rows) {
  split(rows, interaction(info$setup[rows], info$kit[rows], drop = TRUE))
}
materials <- sort(unique(info$material[retained]))
dir.create(agreement_root, recursive = TRUE, showWarnings = FALSE)

# Calculate signed bias and exact cross-scan RMSE from setup means and variances.
primary_metrics <- function(x, material, by_band = FALSE) {
  scans <- by_setup(primary_rows[info$material[primary_rows] == material])
  if (length(scans) < 2L) return(NULL)
  meta <- info[vapply(scans, function(i) i[1], integer(1)), ]
  means <- lapply(scans, function(i) colMeans(x[i, , drop = FALSE]))
  variances <- Map(function(i, mu) {
    colMeans(sweep(x[i, , drop = FALSE], 2, mu)^2)
  }, scans, means)

  do.call(rbind, lapply(combn(seq_along(scans), 2, simplify = FALSE), function(pair) {
    # Orient model pairs alphabetically so the bias sign is consistent.
    pair <- pair[order(meta$model[pair], meta$setup[pair], meta$kit[pair])]
    a <- pair[1]
    b <- pair[2]
    delta <- means[[b]] - means[[a]]
    rmse2 <- delta^2 + variances[[a]] + variances[[b]]
    if (by_band) {
      return(data.frame(
        pair = paste(pair, collapse = "/"),
        comparison = paste(meta$model[b], "-", meta$model[a]),
        reference = meta$model[a] == meta$model[b] &&
          meta$optic_key[a] == meta$optic_key[b],
        wavelength = workflow_bands, bias = delta, rmse = sqrt(rmse2)
      ))
    }
    data.frame(
      comparison = paste(meta$model[b], "-", meta$model[a]),
      reference = meta$model[a] == meta$model[b] &&
        meta$optic_key[a] == meta$optic_key[b],
      bias = mean(delta),
      rmse = sqrt(mean(delta^2 + variances[[a]] + variances[[b]]))
    )
  }))
}

# Plot reflectance and vector-normalized agreement side by side for each material.
write_primary <- function(path) {
  pdf(path, width = 13, height = 8, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  x <- list(Reflectance = 100 * data$x$reflectance, `Vector normalized` = data$x$vn)
  layout(rbind(c(1, 2), c(3, 3)), heights = c(4, 1.55))
  par(oma = c(0, 0, 4.2, 0))

  for (material in materials) {
    panels <- lapply(x, primary_metrics, material = material)
    if (is.null(panels[[1]])) next
    comparisons <- sort(unique(panels[[1]]$comparison[!panels[[1]]$reference]))
    colors <- setNames(if (length(comparisons)) hcl.colors(length(comparisons), "Dark 3")
                       else character(), comparisons)

    for (scale in names(panels)) {
      p <- panels[[scale]]
      ref <- p[p$reference, ]
      limit <- max(abs(p$bias), 1e-8) * 1.08
      unit <- if (scale == "Reflectance") "pp" else "unit-vector scale"
      par(mar = c(4.5, 4.6, 4.2, 1))
      plot(p$bias, p$rmse, type = "n", xlim = c(-limit, limit),
           ylim = c(0, 1.08 * max(p$rmse, 1e-8)),
           xlab = paste0("Signed bias (", unit, ")"),
           ylab = paste0("Cross-scan RMSE (", unit, ")"), main = scale)
      if (nrow(ref) >= 3L) {
        bias_limit <- unname(quantile(abs(ref$bias), 0.9))
        rmse_limit <- unname(quantile(ref$rmse, 0.9))
        rect(-bias_limit, 0, bias_limit, rmse_limit, col = "#E4EFE6", border = NA)
      }
      mtext(sprintf("Same-model, same-optic reference pairs: %d", nrow(ref)),
            side = 3, line = 0.35, cex = 0.78)
      if (nrow(ref) < 3L) {
        mtext("Reference box omitted", side = 3, line = -0.5, cex = 0.72)
      }
      abline(v = 0, lty = 2, col = "grey55")
      points(ref$bias, ref$rmse, pch = 1, col = "grey35")
      cross <- p[!p$reference, ]
      points(cross$bias, cross$rmse, pch = 19, col = colors[cross$comparison])
    }
    par(mar = rep(0, 4))
    plot.new()
    legend("center", c("Same model and optic", comparisons),
           col = c("grey35", colors), pch = c(1, rep(19, length(comparisons))),
           ncol = min(3, length(comparisons) + 1), bty = "n", cex = 0.75)
    mtext(paste("Which primary configurations agree like the same model?", toupper(material)),
          side = 3, outer = TRUE, line = 2.6, font = 2)
    mtext(expression(paste("Green boxes indicate variation between datasets that used the ",
                           bold("same instrument model and optic"))),
          side = 3, outer = TRUE, line = 1.0, cex = 0.86)
  }
}


# Plot wavelength-level signed bias and cross-scan RMSE with the same reference pairs.
write_wavelength <- function(path) {
  spectra <- list(Reflectance = 100 * data$x$reflectance, `Vector normalized` = data$x$vn)
  pdf(path, width = 13, height = 10, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  layout(rbind(c(1, 2), c(3, 4), c(5, 5)), heights = c(4, 4, 1.4))
  par(oma = c(0, 0, 4.2, 0))

  for (material in materials) {
    panels <- lapply(spectra, primary_metrics, material = material, by_band = TRUE)
    if (is.null(panels[[1]])) next
    groups <- sort(unique(panels[[1]]$comparison[!panels[[1]]$reference]))
    palette <- setNames(if (length(groups)) hcl.colors(length(groups), "Dark 3")
                        else character(), groups)
    for (metric in c("bias", "rmse")) {
      for (scale in names(panels)) {
        p <- panels[[scale]]
        ref <- p[p$reference, ]
        unit <- if (scale == "Reflectance") "pp" else "unit-vector scale"
        label <- if (metric == "bias") "Signed bias" else "Cross-scan RMSE"
        limit <- max(1e-8, abs(p[[metric]])) * 1.08
        par(mar = c(4.1, 4.65, 2.7, 1))
        plot(NA_real_, xlim = range(workflow_bands),
             ylim = if (metric == "bias") c(-limit, limit) else c(0, limit),
             xlab = "Wavelength (nm)", ylab = paste0(label, " (", unit, ")"), main = scale)
        if (length(unique(ref$pair)) >= 3L) {
          upper <- tapply(abs(ref[[metric]]), factor(ref$wavelength, levels = workflow_bands),
                          quantile, probs = 0.9)
          lower <- if (metric == "bias") -upper else rep(0, length(upper))
          polygon(c(workflow_bands, rev(workflow_bands)), c(lower, rev(upper)),
                  col = "#E4EFE6", border = NA)
        }
        if (metric == "bias") abline(h = 0, lty = 2, col = "grey55")
        for (z in split(p, p$pair)) {
          color <- if (z$reference[1]) "grey55" else palette[[z$comparison[1]]]
          lines(z$wavelength, z[[metric]], col = adjustcolor(color, alpha.f = 0.5))
        }
      }
    }
    par(mar = rep(0, 4))
    plot.new()
    legend("center", c("Same model and optic", groups), col = c("grey55", palette),
           lty = 1, ncol = min(4, length(groups) + 1), bty = "n", cex = 0.72)
    mtext(paste("Where do primary configurations disagree?", toupper(material)),
          outer = TRUE, side = 3, line = 2.6, font = 2)
    mtext(expression(paste("Green bands indicate variation between datasets that used the ",
                           bold("same instrument model and optic"))),
          outer = TRUE, side = 3, line = 1.0, cex = 0.86)
  }
}

write_primary(file.path(agreement_root, "09a_primary_instrument_agreement.pdf"))
write_wavelength(file.path(agreement_root, "09b_primary_wavelength_agreement.pdf"))
