# Shared instrument and optic colors for the analysis plots.
instrument_color <- function(model, optic = "") {
  clean <- function(x) gsub("[^a-z0-9]", "", tolower(x))
  model <- sub("^(asd|svc|spectralevolution|se)", "", clean(model))
  optic <- sub("^lcrppro", "", rep_len(clean(optic), length(model)))

  base <- c(hr1024i = "#B83A29", naturaspec = "#16704A",
            naturaspecultra = "#178294", rs3500 = "#2D5791",
            fieldspec4 = "#E24485", labspecpro = "#AD087D",
            allasd = "#70004E", allse = "#075447")
  out <- unname(base[model])
  out[is.na(out)] <- "#626B75"
  out[model == "hr1024i" & optic == "smallspot"] <- "#DC6B1D"
  out[model == "hr1024i" & optic == "verysmallspot"] <- "#903321"
  out[model == "naturaspec" & grepl("contact|mini", optic)] <- "#2379A6"
  out
}

# Pair colors stay the same in the summary and wavelength-level figures.
instrument_pair_palette <- function(comparisons) {
  setNames(vapply(strsplit(comparisons, " - ", fixed = TRUE), function(pair) {
    rgb <- rowMeans(col2rgb(instrument_color(pair))) / 255
    grDevices::rgb(rgb[1], rgb[2], rgb[3])
  }, character(1)), comparisons)
}

# Dataset-level QC plots use a shade ramp within the manufacturer's colors.
instrument_family_colors <- function(family, n) {
  endpoints <- switch(family,
    SE = c("#075447", "#29A875", "#44A3C2", "#2D5791"),
    SVC = c("#802519", "#B83A29", "#DC6B1D", "#F3A64C"),
    ASD = c("#70004E", "#AD087D", "#E24485", "#F48BB3")
  )
  grDevices::colorRampPalette(endpoints)(n)
}
