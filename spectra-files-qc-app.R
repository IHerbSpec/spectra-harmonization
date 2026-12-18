# ============================================================
# IHerbSpec data harmonization QC + metadata Shiny app v2
#
# Place this file at the root of the spectra-harmonization repo
# and run with:
#   shiny::runApp("spectra-files-qc-app.R")
#
# Required packages:
#   install.packages(c("shiny", "shinyFiles", "tidyverse", "DT", "plotly", "fs"))
#   remotes::install_github("plant-data/spectrolab") # if spectrolab is not installed
# ============================================================

library(shiny)
library(shinyFiles)
library(tidyverse)
library(DT)
library(plotly)
library(fs)
library(spectrolab)

# ============================================================
# Constants
# ============================================================

VALID_EXTENSIONS <- c("sed", "sig", "asd", "txt")
MIN_EXPECTED_FILES <- 5
UNCLASSIFIED_MATERIAL <- "Unclassified"

DEFAULT_PROJECT_ID <- "dataHarmonization2026"
DEFAULT_BACKGROUND_CLASS <- "BGB"
DEFAULT_HAS_LOW_REFLECTANCE_BACKGROUND <- TRUE
DEFAULT_HAS_BACKGROUND_IN_MEASUREMENT <- FALSE
DEFAULT_PERCENT_BACKGROUND_IN_MEASUREMENT <- 0
DEFAULT_BACKGROUND_DESCRIPTION <- "Musou IR Flock"

VALID_MATERIALS <- c(
  "fab2", "fel3", "fab5", "fel2",
  "magmac-ab", "magmac-ad",
  "pap11", "pap6",
  "phymac-ab", "phymac-ad",
  "pnt1", "pnt2", "pnt3", "pnt4",
  "ravmad-ab", "ravmad-ad",
  "tcb", "tcw", "tvk"
)

# ============================================================
# Helper functions adapted from data-collection-QC/scripts/qc_functions.R
# ============================================================

list_spectral_files <- function(spectra_dir) {
  spectral_files <- list.files(
    spectra_dir,
    pattern = paste0("\\.(", paste(VALID_EXTENSIONS, collapse = "|"), ")$"),
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(spectral_files) == 0) {
    stop(
      "No spectral files found in: ", spectra_dir,
      "\nExpected extensions: .", paste(VALID_EXTENSIONS, collapse = ", .")
    )
  }

  tibble(
    path = spectral_files,
    short_filename = basename(spectral_files),
    extension = str_to_lower(str_extract(basename(spectral_files), "[^.]+$")),
    filename_no_ext = str_remove(basename(spectral_files), "\\.[^.]+$")
  )
}

# Full names and abbreviations from the IHerbSpec protocol, Table 4.5.
PROTOCOL_TARGET_CODES <- c(
  WhiteReference = "W", WhiteCalibratedReference = "WC",
  BlackBackground = "B", BlackCalibratedReference = "BC", Paper = "P",
  LeafAbaxial = "AB", LeafAdaxial = "AD", Leaf = "LF",
  Petal = "PT", Inflorescence = "IF", Bract = "BR", Fruit = "FR",
  "Photosynthetic-SucculentStem" = "PSS", OuterBark = "OB", InnerBark = "IB",
  HerbaceousStem = "HS", Wood = "WD"
)

parse_filenames <- function(file_inventory, kitNumber_default = NA_character_) {
  
  material_regex <- paste0(
    "(?i)(^|_)(?:TC)?(",
    paste(VALID_MATERIALS, collapse = "|"),
    ")(?=_|$)"
  )
  
  target_regex <- "(?i)(?:^|[_.])(TC[A-Z0-9][A-Z0-9-]*)(?=[_.]|$)"
  protocol_classes <- paste0("tc", tolower(unname(PROTOCOL_TARGET_CODES)))
  protocol_lookup <- setNames(
    protocol_classes, paste0("tc", tolower(names(PROTOCOL_TARGET_CODES)))
  )

  parsed <- file_inventory |>
    mutate(
      material_match = str_match(filename_no_ext, material_regex)[, 3],
      target_token = str_to_lower(str_match(filename_no_ext, target_regex)[, 2]),
      kit_target = str_to_lower(material_match),
      # Calibrated standards can append a serial number to the class code.
      protocol_target = coalesce(
        unname(protocol_lookup[target_token]),
        str_replace(target_token, "^(tcwc|tcbc)[0-9][a-z0-9-]*$", "\\1")
      ),
      targetClass = coalesce(kit_target, protocol_target),
      
      material_valid = !is.na(targetClass),
      
      measurementIndex = str_match(filename_no_ext, "(?:^|_)([0-9]+)$")[, 2],
      measurementIndex_int = suppressWarnings(as.integer(measurementIndex)),
      
      kitNumber_from_filename = str_match(filename_no_ext, "_kit?([0-9]+)_([0-9]+)$")[, 2],
      kitNumber = coalesce(
        kitNumber_from_filename,
        na_if(as.character(kitNumber_default), "NA")
      ),
      kitNumber_int = suppressWarnings(as.integer(kitNumber)),
      
      projectId_parsed = NA_character_,
      herbariumCode_parsed = NA_character_,
      
      # For visual QC, group by material only. Do not include kitNumber here,
      # because kitNumber can be blank until export.
      material_id = coalesce(targetClass, UNCLASSIFIED_MATERIAL),
      
      filename_type = case_when(
        !is.na(kit_target) ~ "material_identifier_found",
        protocol_target %in% protocol_classes ~ "protocol_target",
        material_valid ~ "custom_tc_target",
        TRUE ~ "no_valid_material_identifier"
      ),
      
      filename_ok = material_valid
    ) |>
    select(-kit_target, -protocol_target)
  
  list(
    qc = parsed,
    valid = parsed |>
      filter(material_valid),
    
    bad = parsed |>
      filter(!material_valid)
  )
}

check_file_counts <- function(qc_files, min_expected_files = MIN_EXPECTED_FILES) {
  qc_files |>
    count(targetClass, material_id, name = "n_files") |>
    mutate(
      targetClass = coalesce(targetClass, material_id),
      qc_flag = case_when(
        material_id == UNCLASSIFIED_MATERIAL ~ "No target class",
        n_files < min_expected_files ~ paste0("FLAG: fewer than ", min_expected_files, " files"),
        TRUE ~ "OK"
      )
    ) |>
    arrange(desc(qc_flag != "OK"), targetClass)
}

check_missing_materials <- function(valid_files) {
  found <- unique(valid_files$targetClass)
  tibble(missing_material = VALID_MATERIALS[!VALID_MATERIALS %in% found])
}

read_spectral_files <- function(valid_files) {
  read_one_extension <- function(ext) {
    these_files <- valid_files |> filter(extension == ext)
    if (nrow(these_files) == 0) return(NULL)

    read_spectra(
      path = these_files$path,
      format = ext,
      type = "target_reflectance",
      extract_metadata = FALSE
    )
  }

  spec_list <- map(VALID_EXTENSIONS, read_one_extension)
  spec_list <- purrr::compact(spec_list)

  if (length(spec_list) == 0) stop("No readable spectral files found.")

  spec <- if (length(spec_list) == 1) {
    spec_list[[1]]
  } else {
    purrr::reduce(spec_list, spectrolab::combine)
  }

  if (is.list(spec) && !inherits(spec, "spectra")) {
    stop(
      "read_spectra() returned a list, likely because files have incompatible wavelength grids. ",
      "Inspect or resample files before continuing."
    )
  }

  spec
}

spectra_to_long <- function(spec, valid_files) {
  spec_df <- as.data.frame(spec, fix_names = "none", metadata = FALSE)
  names(spec_df)[1] <- "sample_name"
  if (nrow(spec_df) == 1L && nrow(valid_files) == 1L) {
    spec_df$sample_name <- valid_files$short_filename
  }
  extension_pattern <- regex(
    paste0("\\.(", paste(VALID_EXTENSIONS, collapse = "|"), ")$"),
    ignore_case = TRUE
  )

  spec_df |>
    pivot_longer(
      cols = -sample_name,
      names_to = "wavelength",
      values_to = "reflectance"
    ) |>
    mutate(
      wavelength = as.numeric(wavelength),
      filename_no_ext = str_remove(basename(sample_name), extension_pattern)
    ) |>
    left_join(
      valid_files |>
        select(
          filename_no_ext, short_filename, extension, filename_type,
          projectId_parsed, herbariumCode_parsed,
          targetClass, kitNumber, kitNumber_int,
          measurementIndex, measurementIndex_int,
          material_id
        ),
      by = "filename_no_ext"
    ) |>
    filter(!is.na(material_id))
}

read_qc_spectra <- function(qc_files) {
  read_long <- function(files) spectra_to_long(read_spectral_files(files), files)

  # A batch may fail when scans use different wavelength grids.
  if (!anyDuplicated(qc_files$filename_no_ext)) {
    batch <- tryCatch(read_long(qc_files), error = function(e) NULL)
    if (!is.null(batch) && setequal(batch$short_filename, qc_files$short_filename)) {
      return(batch)
    }
  }

  bind_rows(lapply(seq_len(nrow(qc_files)), function(i) {
    file <- qc_files[i, , drop = FALSE]
    tryCatch(read_long(file), error = function(e) {
      warning("QC skipped ", file$short_filename, ": ", conditionMessage(e), call. = FALSE)
      NULL
    })
  }))
}

plot_material_static <- function(spectra_long, material_name, flagged_files = character()) {
  dat <- spectra_long |>
    filter(material_id == material_name) |>
    mutate(
      flagged = short_filename %in% flagged_files,
      file_label = if_else(flagged, paste0(short_filename, " [flagged]"), short_filename)
    )

  label_dat <- dat |>
    group_by(short_filename) |>
    slice_max(wavelength, n = 1) |>
    ungroup()

  ggplot(dat, aes(x = wavelength, y = reflectance, group = short_filename, color = short_filename)) +
    geom_line(aes(linetype = flagged), linewidth = 0.55, alpha = 0.85, show.legend = FALSE) +
    geom_text(
      data = label_dat,
      aes(label = file_label, fontface = if_else(flagged, "bold", "plain")),
      hjust = 0,
      size = 2.5,
      show.legend = FALSE,
      position = position_jitter(width = 0, height = 0.025, seed = 1)
    ) +
    labs(
      title = paste("QC plot:", material_name),
      subtitle = "Each line is one spectral file. Dashed lines are flagged for removal.",
      x = "Wavelength (nm)",
      y = "Reflectance"
    ) +
    scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed")) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.38))) +
    theme_bw() +
    theme(panel.grid.minor = element_blank())
}

plot_material_interactive <- function(spectra_long, material_name, flagged_files = character()) {
  dat <- spectra_long |>
    filter(material_id == material_name) |>
    arrange(short_filename, wavelength)

  p <- plot_ly(source = "qcplot")

  for (fn in unique(dat$short_filename)) {
    one <- dat |> filter(short_filename == fn)
    line_width <- if (fn %in% flagged_files) 4 else 1.5
    p <- add_trace(
      p,
      data = one,
      x = ~wavelength,
      y = ~reflectance,
      type = "scatter",
      mode = "lines",
      name = fn,
      customdata = ~short_filename,
      hovertemplate = paste0(
        "File: %{customdata}<br>",
        "Wavelength: %{x}<br>",
        "Reflectance: %{y}<extra></extra>"
      ),
      line = list(width = line_width)
    )
  }

  p |>
    layout(
      title = paste("QC plot:", material_name),
      xaxis = list(title = "Wavelength (nm)"),
      yaxis = list(title = "Reflectance", autorange = TRUE),
      legend = list(orientation = "v")
    ) |>
    event_register("plotly_click")
}

save_qc_plots <- function(spectra_long, qc_plot_dir, out_dir, output_prefix = "QC",
                          flagged_files = character()) {
  dir_create(qc_plot_dir)
  dir_create(out_dir)

  materials <- spectra_long |>
    distinct(material_id) |>
    arrange(material_id) |>
    pull(material_id)

  for (mat in materials) {
    p <- plot_material_static(spectra_long, mat, flagged_files)
    safe_mat <- str_replace_all(mat, "[^A-Za-z0-9]+", "_")
    ggsave(
      filename = file.path(qc_plot_dir, paste0("QC_", safe_mat, ".png")),
      plot = p,
      width = 10,
      height = 6,
      dpi = 300
    )
  }

  pdf_path <- file.path(out_dir, paste0(output_prefix, "-SpectraPlots.pdf"))
  pdf(pdf_path, width = 10, height = 6)
  on.exit(dev.off(), add = TRUE)
  for (mat in materials) print(plot_material_static(spectra_long, mat, flagged_files))

  pdf_path
}

infer_measurement_settings <- function(instrumentModel) {
  model <- str_to_lower(instrumentModel %||% "")
  case_when(
    str_detect(model, "hr-?1024i|svc") ~ "Low light, 3 second integration time",
    str_detect(model, "naturaspec|natura spec") ~ "Automatic integration, 40 averaging time.",
    TRUE ~ NA_character_
  )
}

build_full_filename_no_ext <- function(projectId, herbariumCode, targetClass, kitNumber, measurementIndex) {
  target_code <- ifelse(
    grepl("^TC", targetClass, ignore.case = TRUE),
    toupper(targetClass),
    paste0("TC", targetClass)
  )
  paste(paste0("PI", projectId), paste0("HC", herbariumCode), target_code, paste0("kit", kitNumber), measurementIndex, sep = "_")
}

export_good_files_and_metadata <- function(valid_files, flagged_files, form_values, out_dir, good_files_dir) {
  dir_create(out_dir)
  dir_create(good_files_dir)
  output_prefix <- build_output_prefix(form_values)

  good_files <- valid_files |>
    filter(filename_type == "material_identifier_found",
           !short_filename %in% flagged_files) |>
    mutate(
      projectId = form_values$projectId,
      herbariumCode = form_values$herbariumCode,
      kitNumber = as.character(form_values$kitNumber),
      measurementIndex = as.character(measurementIndex),
      full_filename_no_ext = build_full_filename_no_ext(
        projectId = projectId,
        herbariumCode = herbariumCode,
        targetClass = targetClass,
        kitNumber = kitNumber,
        measurementIndex = measurementIndex
      ),
      export_file = paste0(full_filename_no_ext, ".", extension),
      export_path = file.path(good_files_dir, export_file)
    )

  duplicate_export_files <- good_files |>
    count(export_file, name = "n") |>
    filter(n > 1)

  if (nrow(duplicate_export_files) > 0) {
    stop("Duplicate export filenames detected. Check targetClass, kitNumber, and measurementIndex values.")
  }

  copy_success <- if (nrow(good_files)) {
    file.copy(from = good_files$path, to = good_files$export_path, overwrite = TRUE)
  } else {
    logical()
  }

  export_log <- good_files |>
    mutate(copy_success = copy_success) |>
    select(
      original_filename = short_filename,
      export_file,
      targetClass,
      kitNumber,
      measurementIndex,
      path,
      export_path,
      copy_success
    )

  write_csv(export_log, file.path(out_dir, "good_files_export_log.csv"))

  metadata <- good_files |>
    transmute(
      fullFilename = export_file,
      originalFilename = short_filename,
      targetClass,
      measurementIndex,
      projectId = form_values$projectId,
      herbariumCode = form_values$herbariumCode,
      kitNumber = as.numeric(kitNumber),
      backgroundClass = form_values$backgroundClass,
      hasLowReflectanceBackground = form_values$hasLowReflectanceBackground,
      hasBackgroundInMeasurement = form_values$hasBackgroundInMeasurement,
      percentBackgroundInMeasurement = form_values$percentBackgroundInMeasurement,
      backgroundDescription = form_values$backgroundDescription,
      whiteReferenceDescription = form_values$whiteReferenceDescription,
      instrumentModel = form_values$instrumentModel,
      opticalSetupDescription = form_values$opticalSetupDescription,
      measurementSettings = form_values$measurementSettings,
      operator = form_values$operator,
      instrumentCalibrationDate = form_values$instrumentCalibrationDate,
      lightSourceType = form_values$lightSourceType,
      distanceTargetToSensor = form_values$distanceTargetToSensor,
      lensFieldOfView = form_values$lensFieldOfView,
      angleLightToSensor = form_values$angleLightToSensor,
      measurementAreaDiameter = form_values$measurementAreaDiameter,
      comment = ""
    ) |>
    arrange(targetClass, as.integer(measurementIndex))

  metadata_path <- file.path(
  out_dir,
  paste0("metadata-", form_values$projectId, "_", output_prefix, ".csv")
  )
  write_csv(metadata, metadata_path)

  files_to_delete <- tibble(
    filename_with_extension = flagged_files,
    reason = "flagged in Shiny app"
  )
  write_csv(files_to_delete, file.path(out_dir, "files_flagged_for_removal.csv"))
  

spectra_pdf_share <- file.path(
  out_dir,
  paste0(output_prefix, "-SpectraPlots.pdf")
)

if (!file.exists(spectra_pdf_share)) {
  warning("QC spectra PDF not found: ", spectra_pdf_share)
  spectra_pdf_share <- NA_character_
}

  share_zip_path <- file.path(
    out_dir,
    paste0("SHARE-", output_prefix, ".zip")
  )

  files_for_zip <- c(
    metadata_path,
    file.path(out_dir, "good_files_export_log.csv"),
    file.path(out_dir, "files_flagged_for_removal.csv"),
    spectra_pdf_share,
    good_files$export_path[copy_success]
  )

  files_for_zip <- files_for_zip[
    !is.na(files_for_zip) & file.exists(files_for_zip)
  ]

  if (file.exists(share_zip_path)) {
    file.remove(share_zip_path)
  }

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)

  setwd(out_dir)

  utils::zip(
    zipfile = share_zip_path,
    files = fs::path_rel(files_for_zip, start = out_dir)
  )

  list(
    good_files = good_files,
    export_log = export_log,
    metadata = metadata,
    metadata_path = metadata_path,
    flagged_path = file.path(out_dir, "files_flagged_for_removal.csv"),
    spectra_pdf_share = spectra_pdf_share,
    share_zip_path = share_zip_path,
    good_files_dir = good_files_dir
  )
  
}

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

make_safe_filename_component <- function(x) {
  x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_replace_all("[^A-Za-z0-9]+", "-") |>
    stringr::str_replace_all("^-|-$", "")
}

build_output_prefix <- function(form_values) {
  paste0(
    "kit",
    make_safe_filename_component(form_values$kitNumber),
    "_",
    make_safe_filename_component(form_values$herbariumCode),
    "_",
    make_safe_filename_component(form_values$instrumentModel)
  )
}

# ============================================================
# Shiny UI
# ============================================================

ui <- fluidPage(
  titlePanel("IHerbSpec data harmonization spectra QC and metadata builder v2"),

  sidebarLayout(
    sidebarPanel(
      h4("1. Load files, check numbers and quality"),
      helpText("Select the folder containing spectral files and click the 'Read files' button. Next, in the 'File Checks' tab to the right, review whether all expected material types and minimum file counts are present (minimum five files per material). Then use the Visual QC tool in the next tab to flag files with abnormal reflectance data. After Visual QC, move on to Step 2 to enter metadata."),
      shinyDirButton("choose_dir", "Choose directory", "Select the folder containing .sed, .sig, .asd, or .txt files"),
      verbatimTextOutput("selected_dir"),
      actionButton("read_files", "Read files and generate QC plots", class = "btn-primary"),
      hr(),
      h4("2. Required metadata"),
      helpText("Enter values for all required metadata fields below, then move to Step 3."),
      numericInput("kitNumber", "kitNumber", value = NA, min = 1, step = 1),
      textInput("herbariumCode", "herbariumCode", value = ""),
      textInput("instrumentModel", "instrumentModel", value = ""),
      textInput("opticalSetupDescription", "opticalSetupDescription", value = ""),
      uiOutput("measurement_settings_ui"),
      hr(),
      h4("3. Confirm auto-populated fields"),
      helpText("These are additional required metadata fields that can be edited as needed. Revise these fields, then move to Step 4."),
      textInput("projectId", "projectId", value = DEFAULT_PROJECT_ID),
      textInput("backgroundClass", "backgroundClass", value = DEFAULT_BACKGROUND_CLASS),
      checkboxInput("hasLowReflectanceBackground", "hasLowReflectanceBackground", value = DEFAULT_HAS_LOW_REFLECTANCE_BACKGROUND),
      checkboxInput("hasBackgroundInMeasurement", "hasBackgroundInMeasurement", value = DEFAULT_HAS_BACKGROUND_IN_MEASUREMENT),
      numericInput("percentBackgroundInMeasurement", "percentBackgroundInMeasurement", value = DEFAULT_PERCENT_BACKGROUND_IN_MEASUREMENT, min = 0, max = 100),
      textInput("backgroundDescription", "backgroundDescription", value = DEFAULT_BACKGROUND_DESCRIPTION),
      textInput("whiteReferenceDescription", "whiteReferenceDescription", value = "Spectralon"),
      hr(),
      h4("4. Optional metadata"),
      helpText("Add values as desired. All entered metadata can be visualized in table format with the third 'Metadata preview' tab at right. Finally, click the 'Generate metadata CSV and shareable files' button below to generate output files."),
      textInput("operator", "operator", value = ""),
      textInput("instrumentCalibrationDate", "instrumentCalibrationDate", value = ""),
      textInput("lightSourceType", "lightSourceType", value = ""),
      textInput("distanceTargetToSensor", "distanceTargetToSensor", value = ""),
      textInput("lensFieldOfView", "lensFieldOfView", value = ""),
      textInput("angleLightToSensor", "angleLightToSensor", value = ""),
      textInput("measurementAreaDiameter", "measurementAreaDiameter", value = ""),
      helpText("The exported metadata CSV includes a blank comment column that can be filled manually after export."),
      hr(),
      actionButton("export", "Generate metadata CSV and shareable files", class = "btn-success"),
      helpText("Output files will be present in the 'shiny_qc_outputs' folder inside the data directory.")
    ),

    mainPanel(
      tabsetPanel(
        tabPanel(
          "File checks",
          h4("All material counts"),
          p("Protocol targets, custom TC targets, and unclassified scans appear in QC plots. The kit export uses the harmonization materials."),
          DTOutput("file_counts"),
          h4("Missing materials (not found in any filename)"),
          DTOutput("missing_materials"),
          h4("Materials with fewer than five samples"),
          DTOutput("flagged_materials"),
          h4("Unclassified files"),
          DTOutput("bad_filenames"),
          h4("QC output status"),
          verbatimTextOutput("qc_status")
        ),
        tabPanel(
          "Visual QC",
          fluidRow(
            column(5, selectInput("material", "Material", choices = character())),
            column(7, checkboxGroupInput("flagged_for_material", "Flag files for removal", choices = character()))
          ),
          plotlyOutput("qc_plot", height = "650px"),
          helpText("Click a spectrum line to toggle that file as flagged for removal. You can also use the checkboxes above."),
          h4("All files flagged for removal"),
          DTOutput("flagged_files")
        ),
        tabPanel(
          "Metadata preview",
          p("The exported metadata CSV includes an additional blank comment field. Users can fill this out manually after export."),
          DTOutput("metadata_preview"),
          h4("Export status"),
          verbatimTextOutput("export_status")
        )
      )
    )
  )
)

# ============================================================
# Shiny server
# ============================================================

server <- function(input, output, session) {
  volumes <- c(Home = fs::path_home(), WorkingDirectory = getwd())
  shinyDirChoose(input, "choose_dir", roots = volumes, session = session, restrictions = system.file(package = "base"))

  spectra_dir <- reactiveVal(NULL)
  parsed_data <- reactiveVal(NULL)
  spectra_long_data <- reactiveVal(NULL)
  pdf_path_val <- reactiveVal(NULL)
  flagged_files <- reactiveVal(character())
  export_result <- reactiveVal(NULL)

  observeEvent(input$choose_dir, {
    selected <- parseDirPath(volumes, input$choose_dir)
    spectra_dir(selected)
  })

  output$selected_dir <- renderText({
    req(spectra_dir())
    spectra_dir()
  })

  output$measurement_settings_ui <- renderUI({
    inferred <- infer_measurement_settings(input$instrumentModel)
    if (is.na(inferred)) {
      textInput("measurementSettings", "measurementSettings", value = "")
    } else {
      textInput("measurementSettings", "measurementSettings", value = inferred)
    }
  })

  observeEvent(input$read_files, {
    req(spectra_dir())

    withProgress(message = "Reading spectral files and generating QC plots", value = 0, {
      incProgress(0.10, detail = "Listing and parsing filenames")
      file_inventory <- list_spectral_files(spectra_dir())
      parsed <- parse_filenames(file_inventory, kitNumber_default = as.character(input$kitNumber))

      out_dir <- file.path(spectra_dir(), "shiny_qc_outputs")
      qc_plot_dir <- file.path(out_dir, "qc_plots")
      good_files_dir <- file.path(out_dir, "good_files_full_filenames")
      dir_create(out_dir)
      dir_create(qc_plot_dir)
      dir_create(good_files_dir)

      write_csv(parsed$bad, file.path(out_dir, "bad_filenames.csv"))
      write_csv(parsed$qc, file.path(out_dir, "parsed_file_inventory.csv"))
      
      incProgress(0.35, detail = "Reading spectra")
      spectra_long <- read_qc_spectra(parsed$qc)
      if (!nrow(spectra_long)) stop("No readable spectra matched the file inventory.")

      incProgress(0.35, detail = "Saving multipage PDF and individual plots")
      pdf_path <- save_qc_plots(spectra_long, qc_plot_dir, out_dir)

      parsed_data(list(
        valid = parsed$valid,
        bad = parsed$bad,
        file_counts = check_file_counts(parsed$qc),
        missing_materials = check_missing_materials(parsed$valid),
        out_dir = out_dir,
        qc_plot_dir = qc_plot_dir,
        good_files_dir = good_files_dir
      ))
      spectra_long_data(spectra_long)
      pdf_path_val(pdf_path)
      flagged_files(character())

      materials <- spectra_long |>
        distinct(material_id) |>
        arrange(material_id) |>
        pull(material_id)
      updateSelectInput(session, "material", choices = materials, selected = materials[1])

      incProgress(0.20, detail = "Done")
    })
  })

  output$file_counts <- renderDT({
    req(parsed_data())
    datatable(
      parsed_data()$file_counts |> select(-material_id),
      options = list(pageLength = 25)
    )
  })

  output$missing_materials <- renderDT({
    req(parsed_data())
    datatable(parsed_data()$missing_materials, options = list(pageLength = 25))
  })

  output$flagged_materials <- renderDT({
    req(parsed_data())
    flagged <- parsed_data()$file_counts |>
      filter(material_id != UNCLASSIFIED_MATERIAL, n_files < MIN_EXPECTED_FILES) |>
      select(-material_id)
    datatable(flagged, options = list(pageLength = 25))
  })

  output$bad_filenames <- renderDT({
    req(parsed_data())
    datatable(parsed_data()$bad, options = list(pageLength = 100, scrollX = TRUE))
  })

  output$qc_status <- renderText({
    req(parsed_data(), pdf_path_val())
    paste(
      "Multipage PDF:", pdf_path_val(),
      "\nIndividual PNGs:", parsed_data()$qc_plot_dir,
      "\nParsed inventory:", file.path(parsed_data()$out_dir, "parsed_file_inventory.csv"),
      "\nFile counts:", file.path(parsed_data()$out_dir, "file_counts_by_material.csv"),
      sep = ""
    )
  })

  observeEvent(parsed_data(), {
    write_csv(parsed_data()$file_counts, file.path(parsed_data()$out_dir, "file_counts_by_material.csv"))
    if (nrow(parsed_data()$missing_materials) > 0) {
      write_csv(parsed_data()$missing_materials, file.path(parsed_data()$out_dir, "missing_materials_warning.csv"))
    }
  })

  observeEvent(input$material, {
    req(parsed_data(), input$material)
    choices <- spectra_long_data() |>
      filter(material_id == input$material) |>
      distinct(short_filename) |>
      arrange(short_filename) |>
      pull(short_filename)
    updateCheckboxGroupInput(
      session,
      "flagged_for_material",
      choices = choices,
      selected = intersect(choices, flagged_files())
    )
  }, ignoreInit = TRUE)

  observeEvent(input$flagged_for_material, {
    req(parsed_data(), input$material)
    choices <- spectra_long_data() |>
      filter(material_id == input$material) |>
      distinct(short_filename) |>
      pull(short_filename)

    old <- flagged_files()
    new <- union(setdiff(old, choices), input$flagged_for_material %||% character())
    flagged_files(sort(unique(new)))
  }, ignoreInit = TRUE)

  observeEvent(event_data("plotly_click", source = "qcplot", priority = "event"), {
    click <- event_data("plotly_click", source = "qcplot", priority = "event")
    req(click$customdata)
    fn <- click$customdata[[1]]
    old <- flagged_files()
    new <- if (fn %in% old) setdiff(old, fn) else union(old, fn)
    flagged_files(sort(unique(new)))

    if (!is.null(input$material) && !is.null(parsed_data())) {
      choices <- spectra_long_data() |>
        filter(material_id == input$material) |>
        distinct(short_filename) |>
        arrange(short_filename) |>
        pull(short_filename)
      updateCheckboxGroupInput(
        session,
        "flagged_for_material",
        choices = choices,
        selected = intersect(choices, flagged_files())
      )
    }
  }, ignoreInit = TRUE)

  output$qc_plot <- renderPlotly({
    req(spectra_long_data(), input$material)
    plot_material_interactive(spectra_long_data(), input$material, flagged_files())
  })

  output$flagged_files <- renderDT({
    tibble(filename_with_extension = flagged_files(), reason = "flagged in Shiny app") |>
      datatable(options = list(pageLength = 10))
  })

  current_form_values <- reactive({
    list(
      projectId = input$projectId,
      herbariumCode = input$herbariumCode,
      kitNumber = input$kitNumber,
      backgroundClass = input$backgroundClass,
      hasLowReflectanceBackground = input$hasLowReflectanceBackground,
      hasBackgroundInMeasurement = input$hasBackgroundInMeasurement,
      percentBackgroundInMeasurement = input$percentBackgroundInMeasurement,
      backgroundDescription = input$backgroundDescription,
      whiteReferenceDescription = input$whiteReferenceDescription,
      instrumentModel = input$instrumentModel,
      opticalSetupDescription = input$opticalSetupDescription,
      measurementSettings = input$measurementSettings,
      operator = input$operator,
      instrumentCalibrationDate = input$instrumentCalibrationDate,
      lightSourceType = input$lightSourceType,
      distanceTargetToSensor = input$distanceTargetToSensor,
      lensFieldOfView = input$lensFieldOfView,
      angleLightToSensor = input$angleLightToSensor,
      measurementAreaDiameter = input$measurementAreaDiameter
    )
  })

  metadata_preview_data <- reactive({
    req(parsed_data())
    form <- current_form_values()
    required_values <- c(
      herbariumCode = input$herbariumCode,
      kitNumber = as.character(input$kitNumber),
      whiteReferenceDescription = input$whiteReferenceDescription,
      instrumentModel = input$instrumentModel,
      opticalSetupDescription = input$opticalSetupDescription,
      measurementSettings = input$measurementSettings
    )
    
    required_values <- stringr::str_trim(required_values)
    
    required_missing <- names(required_values)[
      is.na(required_values) | required_values == ""
    ]
    
    validate(
      need(
        length(required_missing) == 0,
        paste("Enter required metadata before previewing:", paste(required_missing, collapse = ", "))
      )
    )
    parsed_data()$valid |>
      filter(filename_type == "material_identifier_found",
             !short_filename %in% flagged_files()) |>
      transmute(
        fullFilename = paste0(
          build_full_filename_no_ext(
            form$projectId,
            form$herbariumCode,
            targetClass,
            form$kitNumber,
            measurementIndex
          ),
          ".",
          extension
        ),
        originalFilename = short_filename,
        targetClass,
        measurementIndex,
        projectId = form$projectId,
        herbariumCode = form$herbariumCode,
        kitNumber = as.numeric(form$kitNumber),
        backgroundClass = form$backgroundClass,
        hasLowReflectanceBackground = form$hasLowReflectanceBackground,
        hasBackgroundInMeasurement = form$hasBackgroundInMeasurement,
        percentBackgroundInMeasurement = form$percentBackgroundInMeasurement,
        backgroundDescription = form$backgroundDescription,
        whiteReferenceDescription = form$whiteReferenceDescription,
        instrumentModel = form$instrumentModel,
        opticalSetupDescription = form$opticalSetupDescription,
        measurementSettings = form$measurementSettings,
        operator = form$operator,
        instrumentCalibrationDate = form$instrumentCalibrationDate,
        lightSourceType = form$lightSourceType,
        distanceTargetToSensor = form$distanceTargetToSensor,
        lensFieldOfView = form$lensFieldOfView,
        angleLightToSensor = form$angleLightToSensor,
        measurementAreaDiameter = form$measurementAreaDiameter,
        comment = ""
      ) |>
      arrange(targetClass, as.integer(measurementIndex))
  })

  output$metadata_preview <- renderDT({
    req(metadata_preview_data())
    datatable(metadata_preview_data(), options = list(pageLength = 10, scrollX = TRUE))
  })

  observeEvent(input$export, {
    req(parsed_data())
    
    required_values <- c(
      herbariumCode = input$herbariumCode,
      kitNumber = as.character(input$kitNumber),
      whiteReferenceDescription = input$whiteReferenceDescription,
      instrumentModel = input$instrumentModel,
      opticalSetupDescription = input$opticalSetupDescription,
      measurementSettings = input$measurementSettings
    )
    
    required_values <- stringr::str_trim(required_values)
    
    required_missing <- names(required_values)[
      is.na(required_values) | required_values == ""
    ]
    
    if (length(required_missing) > 0) {
      showModal(modalDialog(
        title = "Required fields are missing",
        paste("Please fill:", paste(required_missing, collapse = ", ")),
        easyClose = TRUE
      ))
      return(NULL)
    }
    
    files_to_export <- parsed_data()$valid |>
      filter(filename_type == "material_identifier_found",
             !short_filename %in% flagged_files())

    low_export_counts <- files_to_export |>
    count(targetClass, name = "n_exported") |>
      filter(n_exported < MIN_EXPECTED_FILES)
    
output_prefix <- build_output_prefix(current_form_values())

final_pdf_path <- save_qc_plots(
  spectra_long = spectra_long_data(),
  qc_plot_dir = parsed_data()$qc_plot_dir,
  out_dir = parsed_data()$out_dir,
  output_prefix = output_prefix,
  flagged_files = flagged_files()
)

pdf_path_val(final_pdf_path)

temporary_pdf_path <- file.path(parsed_data()$out_dir, "QC-SpectraPlots.pdf")

if (file.exists(temporary_pdf_path)) {
  file.remove(temporary_pdf_path)
}

    result <- export_good_files_and_metadata(
      valid_files = parsed_data()$valid,
      flagged_files = flagged_files(),
      form_values = current_form_values(),
      out_dir = parsed_data()$out_dir,
      good_files_dir = parsed_data()$good_files_dir
    )
    
    export_result(result)
    
    
    if (nrow(low_export_counts) > 0) {
      showModal(modalDialog(
        title = "Export complete, with warning",
        p(paste("Sharable ZIP, metadata CSV, renamed files, and QC outputs were written to:", parsed_data()$out_dir)),
        p(
          "Warning: some materials have fewer than ",
          MIN_EXPECTED_FILES,
          " unflagged measurements in the exported files and metadata spreadsheet."
        ),
        renderTable(low_export_counts),
        p("Please add these files and redo export before downstream analysis."),
        easyClose = TRUE
      ))
    } else {
      showModal(modalDialog(
        title = "Export complete",
        paste("Sharable ZIP, metadata CSV, renamed files, and QC outputs were written to:", parsed_data()$out_dir),
        easyClose = TRUE
      ))
    }
  })

  output$export_status <- renderText({
    req(export_result())
    result <- export_result()
    paste(
      "Metadata CSV: ", result$metadata_path,
      "\nGood files folder: ", result$good_files_dir,
      "\nSpectra plots PDF: ", result$spectra_pdf_share,
      "\nShare ZIP: ", result$share_zip_path,
      "\nFlagged-file CSV: ", result$flagged_path,
      "\nFiles exported: ", nrow(result$good_files),
      "\nFiles flagged for removal: ", length(flagged_files()),
      "\n\nThe metadata CSV includes a blank 'comment' field. Fill this out manually after export if needed.",
      sep = ""
    )
  })
}

shinyApp(ui, server)
