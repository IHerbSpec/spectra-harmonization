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

# Define the optic contrasts. The SE contact group includes contact miniProbes.
contrasts <- list(
  list(title = "SVC: small minus large", model = "hr1024i",
       a = "smallspot", b = "largespot"),
  list(title = "SVC: very small minus large", model = "hr1024i",
       a = "verysmallspot", b = "largespot"),
  list(title = "SVC: very small minus small", model = "hr1024i",
       a = "verysmallspot", b = "smallspot"),
  list(title = "SE NaturaSpec: contact minus surface", model = "naturaspec",
       a = c("contactprobe", "contactminiprobe", "reflectancecontactminiprobe"),
       b = "surfaceprobe")
)

# Build differences between median reflectance spectra of the same material.
# Prefer verified same-unit/same-kit matches, then same-kit setup comparisons,
# then across-kit setup comparisons. Each panel uses one matching level.
optic_differences <- function(spec, x) {
  optic <- sub("^lcrppro", "", info$optic_key)
  candidates <- which(retained & info$model_key == spec$model)
  pairs <- lapply(materials, function(material) {
    rows <- candidates[info$material[candidates] == material]
    a <- by_setup(rows[optic[rows] %in% spec$a])
    b <- by_setup(rows[optic[rows] %in% spec$b])
    if (!length(a) || !length(b)) return(NULL)
    medians <- function(groups) lapply(groups, function(i) {
      apply(x[i, , drop = FALSE], 2, median)
    })
    ma <- medians(a)
    mb <- medians(b)
    sd_a <- lapply(a, function(i) relative_sd(x[i, , drop = FALSE]))
    sd_b <- lapply(b, function(i) relative_sd(x[i, , drop = FALSE]))
    grid <- expand.grid(a = seq_along(a), b = seq_along(b))
    lapply(seq_len(nrow(grid)), function(i) {
      j <- grid$a[i]
      k <- grid$b[i]
      ia <- a[[j]][1]
      ib <- b[[k]][1]
      same_kit <- info$kit[ia] == info$kit[ib]
      same_unit <- nzchar(info$unit[ia]) && info$unit[ia] == info$unit[ib]
      list(material = material, level = if (same_kit && same_unit) 1L
                                       else if (same_kit) 2L else 3L,
           value = ma[[j]] - mb[[k]],
           first = sd_a[[j]], second = sd_b[[k]],
           across = relative_sd(rbind(ma[[j]], mb[[k]])))
    })
  })
  unlist(pairs, recursive = FALSE)
}


# Summarize matched pairs within each material before averaging materials.
optic_panel <- function(spec, x, fields) {
  pairs <- optic_differences(spec, x)
  if (!length(pairs)) return(NULL)
  level <- min(vapply(pairs, function(p) p$level, integer(1)))
  pairs <- Filter(function(p) p$level == level, pairs)
  groups <- split(pairs, vapply(pairs, function(p) p$material, character(1)))
  curves <- lapply(fields, function(field) {
    do.call(rbind, lapply(groups, function(g) {
      finite_means(do.call(rbind, lapply(g, function(p) p[[field]])))
    }))
  })
  list(curves = curves, level = level, n = length(groups), pairs = length(pairs))
}

write_optic_pdf <- function(path, difference) {
  spectra <- list(Reflectance = 100 * data$x$reflectance, `Vector normalized` = data$x$vn)
  fields <- if (difference) "value" else c("first", "second", "across")
  designs <- c("Same unit and kit", "Same kit, setup difference", "Across kits, setup difference")
  pdf(path, width = 16, height = 8.3, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(2, 4), mar = c(4, 4.3, 3.1, 0.8), oma = c(0, 0, 4, 0))

  for (scale in names(spectra)) {
    panels <- lapply(contrasts, optic_panel, x = spectra[[scale]], fields = fields)
    limit <- 1.05 * max(c(1e-8, abs(unlist(lapply(panels, function(p) {
      if (is.null(p)) return(numeric())
      if (difference) unlist(p$curves) else unlist(lapply(p$curves, finite_means))
    })))), na.rm = TRUE)
    units <- if (scale == "Reflectance") "pp" else "unit-vector scale"

    for (i in seq_along(panels)) {
      p <- panels[[i]]
      contrast <- contrasts[[i]]
      colors <- c(instrument_color(contrast$model, c(contrast$a[1], contrast$b)),
                  "#252525")
      plot(NA_real_, xlim = range(workflow_bands),
           ylim = if (difference) c(-limit, limit) else c(0, limit),
           xlab = "Wavelength (nm)",
           ylab = if (difference) paste0("Signed difference (", units, ")") else "Relative SD (%)",
           main = contrasts[[i]]$title, cex.main = 0.9)
      if (i == 1L) mtext(scale, side = 3, line = 2.15, font = 2, cex = 0.9)
      if (is.null(p)) {
        text(mean(workflow_bands), mean(par("usr")[3:4]), "No eligible pairs", cex = 0.8)
        next
      }
      mtext(sprintf("%s | %d materials", designs[p$level], p$n),
            side = 3, line = 0.2, cex = 0.64)
      if (difference) {
        abline(h = 0, lty = 2, col = "grey60")
        matlines(workflow_bands, t(p$curves[[1]]), lty = 1,
                 col = adjustcolor(colors[1], alpha.f = 0.28))
        lines(workflow_bands, finite_means(p$curves[[1]]), lwd = 2.2, col = colors[1])
      } else {
        for (j in seq_along(fields)) {
          lines(workflow_bands, finite_means(p$curves[[j]]),
                col = colors[j], lwd = 1.8, lty = c(1, 2, 1)[j])
        }
      }
    }
  }

  mtext(if (difference) "Do optical setups systematically shift spectra?"
        else "How does repeatability compare across optics?",
        side = 3, outer = TRUE, line = 2.6, font = 2, cex = 1.22)
  mtext(if (difference) "First optic minus second | Thin: materials | Bold: mean across materials"
        else "Solid: repeat scans, first optic | Dashed: repeat scans, second optic | Black: across optic medians",
        side = 3, outer = TRUE, line = 1, cex = 0.85)
}

write_optic_pdf(file.path(agreement_root, "08a_optic_relative_sd.pdf"), FALSE)
write_optic_pdf(file.path(agreement_root, "08b_optic_signed_difference.pdf"), TRUE)
