# Set the transfer direction and load machine summaries at the most common optic.
source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")
args <- setdiff(commandArgs(trailingOnly = TRUE), "--transfer")
source_model <- if (length(args) >= 1L) args[1] else "NaturaSpec"
target_model <- if (length(args) >= 2L) args[2] else "HR-1024i"
if (source_model == target_model) stop("Choose different source and target models.")
curves <- machine_profiles(read_analysis_data(), statistic = "median")[[1L]]

# Pool machine medians with equal weight within each model and material.
model_centers <- function(model) {
  selected <- curves[curves$model == model, ]
  centers <- lapply(split(selected, selected$material), function(z) {
    colMeans(matrix(z$value, ncol = length(workflow_bands), byrow = TRUE))
  })
  do.call(rbind, centers)
}
x <- model_centers(source_model)
y <- model_centers(target_model)
materials <- agreement_material_order(intersect(rownames(x), rownames(y)))
if (length(materials) < 3L) stop("Transfer requires at least three shared materials across the chosen models.")
x <- x[materials, , drop = FALSE]
y <- y[materials, , drop = FALSE]

# Score amplitude and shape separately. A unit-vector comparison has no calibrated amplitude.
rmse <- function(a, b) sqrt(mean((a - b)^2))
unit <- function(x) {
  norm <- sqrt(sum(x^2))
  if (norm > 0) x / norm else rep(NA_real_, length(x))
}
snv <- function(x) {
  spread <- sd(x)
  if (spread > 0) (x - mean(x)) / spread else rep(NA_real_, length(x))
}
angle <- function(a, b) acos(max(-1, min(1, sum(unit(a) * unit(b))))) * 180 / pi

# Hold out one entire material at a time, then fit the transfer on the remaining materials.
has_pls <- requireNamespace("pls", quietly = TRUE)
if (!has_pls) message("Install the optional 'pls' package to include PLS regression.")
scores <- lapply(seq_along(materials), function(i) {
  a <- x[-i, , drop = FALSE]
  b <- y[-i, , drop = FALSE]
  query <- x[i, ]
  truth <- y[i, ]
  xa <- colMeans(a)
  yb <- colMeans(b)
  ac <- sweep(a, 2, xa)
  bc <- sweep(b, 2, yb)
  denominator <- colSums(ac^2)
  slope <- colSums(ac * bc) / ifelse(denominator > 0, denominator, Inf)
  linear <- yb + slope * (query - xa)
  prediction <- list("Reflectance" = query, "Band-by-band regression" = linear)
  if (has_pls) {
    components <- min(2L, qr(ac)$rank, nrow(a) - 1L)
    if (components > 0L) {
      fit <- tryCatch(pls::simpls.fit(a, b, ncomp = components), error = function(e) {
        warning("PLS skipped for ", materials[i], ": ", conditionMessage(e))
        NULL
      })
      if (!is.null(fit)) {
        prediction[["PLS regression"]] <- as.numeric(
          (query - fit$Xmeans) %*% fit$coefficients[, , components] + fit$Ymeans)
      }
    }
  }
  calibrated <- do.call(rbind, lapply(names(prediction), function(method) {
    p <- prediction[[method]]
    data.frame(method = method, reflectance_rmse_pp = 100 * rmse(p, truth),
               spectral_angle_deg = angle(p, truth), unit_vector_rmse = rmse(unit(p), unit(truth)),
               snv_rmse = NA_real_)
  }))
  shape <- data.frame(method = c("Vector normalization", "Standard normal variate"),
                      reflectance_rmse_pp = NA_real_,
                      spectral_angle_deg = c(angle(query, truth), NA_real_),
                      unit_vector_rmse = c(rmse(unit(query), unit(truth)), NA_real_),
                      snv_rmse = c(NA_real_, rmse(snv(query), snv(truth))))
  data.frame(source_model = source_model, target_model = target_model,
             held_out_material = materials[i], n_training_materials = nrow(a),
             rbind(calibrated, shape), row.names = NULL)
})
result <- do.call(rbind, scores)

# Report each metric on its own scale and preserve the per-material holdout scores.
dir.create(agreement_root, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(agreement_root, "09_transformation_comparison")
write.csv(result, paste0(stem, ".csv"), row.names = FALSE, na = "")
pdf(paste0(stem, ".pdf"), width = 11, height = 8)
tryCatch({
  par(mfrow = c(2, 2), mar = c(7, 4.4, 3, 1), oma = c(0, 0, 2.4, 0))
  methods <- unique(result$method)
  method_colors <- setNames(hcl.colors(length(methods), "Dark 3"), methods)
  axes <- c(reflectance_rmse_pp = "Reflectance RMSE (pp)",
            spectral_angle_deg = "Spectral angle (degrees)",
            unit_vector_rmse = "Unit-vector RMSE", snv_rmse = "SNV-scale RMSE")
  for (metric in names(axes)) {
    finite <- is.finite(result[[metric]])
    if (!any(finite)) {
      plot.new()
      title(axes[[metric]])
      text(0.5, 0.5, "No finite comparisons")
      next
    }
    d <- result[finite, , drop = FALSE]
    position <- match(d$held_out_material, materials)
    offset <- seq(-0.22, 0.22, length.out = length(methods))
    plot(position + offset[match(d$method, methods)], d[[metric]],
         xlim = c(0.5, length(materials) + 0.5), xaxt = "n", xlab = "",
         ylab = axes[[metric]], main = paste(source_model, "to", target_model),
         col = method_colors[d$method], pch = 19)
    axis(1, at = seq_along(materials), labels = materials, las = 2, cex.axis = 0.75)
    shown <- methods[methods %in% d$method]
    legend("topright", shown, col = method_colors[shown], pch = 19, bty = "n", cex = 0.65)
  }
  mtext(agreement_question(9), side = 3, outer = TRUE, line = 0.6, font = 2)
}, finally = dev.off())
