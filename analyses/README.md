# IHerbSpec cross-instrument spectral harmonization

Compare repeatability across scans, characterize differences across instrument–optic setups, and identify whether spectra can be pooled with little or no additional processing.

## Layout and setup

Run commands from the repository root. Install the same [spectrolab](https://github.com/plant-data/spectrolab) version used with the QC app. The analysis scripts use base R apart from the native spectral reader and optional PLS regression through the `pls` package.

| Path | Contents |
|---|---|
| `analyses/data/shared-folders/` | Unzipped submissions, one folder per dataset |
| `analyses/data/processed-datasets/` | Analysis-ready reflectance and vector-normalized CSVs |
| `analyses/config/` | Dataset exclusions, reviewed detector settings, and figure styles |
| `analyses/scripts/` | Numbered workflow entry points |
| `analyses/auxiliary/` | Shared analysis and plotting functions |
| `analyses/old_scripts/` | Standalone older scripts |
| `analyses/outputs/` | QC reports, preprocessing logs, figures, and summary tables |
| `analyses/docs/`, `analyses/tests/` | Methods notes and checks |

## 1. Collect spectra and run preliminary QC (see main repo `README.md`)

Each group measures the kit materials and runs `shiny::runApp("spectra-files-qc-app.R")` in R. Flag individual scans, export the accepted scans and metadata, then unzip the submission in `analyses/data/shared-folders/`. Each dataset folder should contain its `metadata-*.csv` and `good_files_full_filenames/`.

## 2. Review datasets by instrument family. 
### And iterate to exclude datasets from downstream analyses.

```bash
Rscript analyses/scripts/01_review_datasets.R
```

Open the PDFs in `analyses/outputs/qc/`: **SpectralEvolution_by_material.pdf** (including RS-3500), **HR1024i_by_material.pdf**, and **ASD_by_material.pdf**. Each page shows the individual scans for one material, colored by dataset.

To revise the datasets for these plots and downstream analyses:
1. Use the file `analyses/config/list_excluded_datasets.txt` to define the datasets to be excluded from downstream analyses.
2. Check `analyses/outputs/foreoptic_not_none.txt` for `.sed` files reporting foreoptic settings other than `None`. The report includes the source path and header line.
3. Record exclusions using one exact dataset folder name per line. Use `#` to record a reason. Rerun the same command after editing the list or adding submissions. Excluded spectra stay on the QC figures as dashed lines labeled `[excluded]`. Preprocessing uses the same list to select retained datasets.

Note: The supplied list records the reviewed Maine NaturaSpec and HUH SN25394F6 datasets, the three MO runs (both white-reference-corrected runs and the uncorrected contact-probe run), and the noisy CIRAD–ALF pen-probe run. Review the physical foreoptic and reference settings for Maine and HUH. Confirm the IRD–MPL optic with the Montpellier group. Its spectra resemble the pen-probe dataset, and its status remains open.

### To make smaller copies of the QC PDFs

Run this from `analyses/outputs/qc/`. Ghostscript writes a `_small.pdf` copy of each `*by_material.pdf` at 190 dpi.

```bash
bash <<'BASH'
set -e
shopt -s nullglob

for pdf in *by_material.pdf; do
  output="${pdf%.pdf}_small.pdf"
  gs -sDEVICE=pdfimage24 -r190 -sCompression=Flate \
    -o "$output" "$pdf"
  printf 'Created %s\n' "$output"
done
BASH
```

## 3. Review detector joins and build the analysis-ready CSV files

```bash
Rscript analyses/scripts/02_preview_sensor_joins.R
Rscript analyses/scripts/03_preprocess.R
```

Run the preview first. Open the `##_DATASET_grid##.pdf` files in the latest runs under `analyses/outputs/qc/detector-joins/native/` and `analyses/outputs/qc/detector-joins/preview/`. The native `grid_diagnostics.csv` maps each plot to its dataset and lists candidate splice wavelengths. The preview PDFs show the original and matched spectra.

Edit `analyses/config/instrument_optic_review.csv`. Confirm `instrument_standard`, `optic_standard`, and `configurationId`. Choose `TRUE` or `FALSE` for `apply_sensor_matching`, and set the splice wavelengths, matching windows, and fixed detector where applicable. A scan with overlapping native bands still needs splice wavelengths for band selection when matching is `FALSE`. New submissions are added as `REVIEW`. Rerun Step 02 after editing the table.

Run Step 03 once the settings are edited. The script matches scans to metadata, applies approved detector matching, and Gaussian-resamples onto **400–2400 nm at 5 nm intervals**. Inspect `preprocessing_log.csv` in the latest run under `analyses/outputs/qc/preprocessing/`.

The CSVs in `analyses/data/processed-datasets/` combine scan identifiers, source metadata, standardized setup fields, and 401 spectral bands:

- `master_spectra_400-2400_5nm.csv` contains preprocessed reflectance.
- `master_spectra_400-2400_5nm_vn.csv` contains vector-normalized spectra for the same scans. Multiplying each normalized band by that scan’s stored `vector_norm` recovers its preprocessed reflectance, up to CSV rounding.

---

## Analyses of dataset agreement

Curated datasets (by Dawson on 18-Dec-2026) and master csv files with metadata and spectra can be accessed here:
Datasets folder: https://drive.google.com/drive/folders/14RLlQVWEf6_NyuK5tpJKWBwGoPphQQGV?usp=drive_link
reflectance master: https://drive.google.com/file/d/1z9dthQWUVfA1AxLfEjvo1Yb8b2bcoffd/view?usp=sharing
vector normalized master: https://drive.google.com/file/d/1pFHwlGHRDqpME71d2-aYxccWjntARhpx/view?usp=sharing

### 4. Material and machine repeatability I: RMS SD heatmap

Which materials and machine–optic setups give the most consistent repeat scans overall?

Use individual repeat scans to summarize variability for each material and machine–optic setup. The heatmaps show the root mean square of wavelength-specific standard deviations (RMS SD) across 401 bands. Lower values indicate more consistent repeat scans.

```bash
Rscript analyses/scripts/04_material_and_machine_repeatability.R
```

Open 04_material_and_machine_repeatability.pdf and the matching CSV in analyses/outputs/agreement/. The PDF shows reflectance and vector-normalized results on separate pages. On each page, materials are ordered from lowest to highest average RMS SD left to right, and setups are ordered from lowest to highest top to bottom. The bottom row shows the average for each material, and the rightmost column shows the average for each setup.

Reflectance RMS SD is reported in percentage points. The ranking can change after vector normalization removes overall magnitude differences, because scan-to-scan variation in magnitude and shape can differ by material and setup.

### 5. Material and machine repeatability II: Relative SD of repeat scans by wavelength

At which wavelengths do repeat scans vary most within each machine–optic setup?

Use individual reflectance and vector-normalized scans to calculate relative SD at each wavelength within each dataset and kit. When a dataset includes multiple kits, average their relative SD curves. Relative SD is the standard deviation divided by the mean at that wavelength, expressed as a percentage.

```bash
Rscript analyses/scripts/05_internal_consistency.R
```

Open both PDFs in analyses/outputs/agreement/:

- 05_internal_consistency.pdf shows paired reflectance and vector-normalized panels for all materials.
- 05_internal_consistency_primary_optics.pdf shows PNT3, PNT1, PAP11, MAGMAC-AD, and TVK, with reflectance on top and vector-normalized spectra below.

Thin solid lines show repeat-scan variability for individual datasets. Thick solid lines average those curves within each instrument–optic configuration. In the focused PDF, dashed All ASD and All SE lines average the curves across the selected datasets for each manufacturer. Lower curves indicate more consistent repeat scans. Relative SD can be large where mean reflectance is close to zero.

#### 5b. Measurement variability with different optical setups

Does repeat-scan variability differ among optics for homogeneous materials and leaves?

Run after Step 03.

```bash
Rscript analyses/scripts/05b_optic_repeatability.R
```

Open the two PDFs in `analyses/outputs/agreement/`:

- `05b_homogeneous_optic_repeatability.pdf` shows PNT1, TCW, PNT2, and PAP11.
- `05b_leaf_optic_repeatability.pdf` shows the abaxial and adaxial surfaces of MAGMAC, PHYMAC, and RAVMAD.

Both figures show wavelength-specific relative SD, with reflectance on the first page and vector-normalized spectra on the second. Compare large and small SVC spots within each site–kit row. TAES also shows its very small spot. The MO row compares the surface and contact probes. The excluded MO contact run is included here for exploratory comparison. Its preprocessing logs are saved under `analyses/outputs/qc/optic-repeatability/`.

### 6. Median spectra across machines I: Median reflectance and vector-normalized curves

How do typical spectra differ in magnitude and shape across machine–optic setups?

Calculate one median spectrum per dataset and material, separately from the reflectance scans and the vector-normalized scans. Each line shows one dataset, colored by instrument and optic. The main view uses the most common retained optic for each model.

```bash
Rscript analyses/scripts/06_plot_median_spectra.R
```

Open 06_median_spectra_by_material.pdf and the matching CSV in analyses/outputs/agreement/. Compare the reflectance panels for differences in magnitude and shape. Use the vector-normalized panels to see which shape differences persist after removing overall magnitude differences.

### 7. Median spectra across machines II: Relative SD of median spectra by wavelength

At which wavelengths do median spectra vary more across machines than repeat scans vary within a machine?

Use one median spectrum per dataset and material to calculate relative SD across machines at each wavelength. A standalone instrument–optic comparison requires at least two dataset medians for that material and scale.

```bash
Rscript analyses/scripts/07_between_machine_consistency.R
```

Open both PDFs in analyses/outputs/agreement/:

- 07_between_machine_consistency.pdf shows paired reflectance and vector-normalized panels for all materials.
- 07_between_machine_consistency_five_materials.pdf shows PNT3, PNT1, PAP11, MAGMAC-AD, and TVK in the same layout as the focused Step 5 PDF.

Solid lines show relative SD across dataset medians within an instrument–optic configuration. Short dashes show average repeat-scan variability within datasets. In the focused PDF, long dashes show relative SD across the selected ASD or SE dataset medians, including datasets from configurations represented by a single dataset.

Compare a solid line with the short-dashed line of the same color. If the solid line is higher at a given wavelength, the median spectra vary more across machines than repeat scans typically vary within a machine. When machines measured different pieces from different kits, the solid line can also reflect variation among those pieces.

### 8. Agreement across optical configurations

Do different optics change scan repeatability or systematically shift spectra?

```bash
Rscript analyses/scripts/08_optic_agreement.R
```

Open both PDFs in analyses/outputs/agreement/. Each figure compares the SVC large, small, and very small spots and the NaturaSpec contact and surface probes. Reflectance is shown on top and vector-normalized spectra below. White-reference-corrected runs are excluded.

- 08a_optic_relative_sd.pdf compares repeat-scan relative SD within each optic with the relative SD across the two optics’ median spectra. A higher across-optic curve indicates wavelengths where the optic comparison shows more variability than repeat scans under either optic.
- 08b_optic_signed_difference.pdf shows the first optic’s median spectrum minus the second optic’s median spectrum at each wavelength. Thin curves show individual materials. The bold curve averages materials equally. Positive values mean the first optic reads higher.

The script prioritizes comparisons from the same physical instrument and kit. Where those matches are unavailable, the panels are labeled as setup differences because instrument units or kits may also contribute to the observed differences.

### 9. Agreement across primary instrument configurations

Which setups agree as closely as datasets collected with the same instrument model and optic, and over which wavelengths?

```bash
Rscript analyses/scripts/09_primary_instrument_agreement.R
```

Open both PDFs in analyses/outputs/agreement/. These figures compare setups using the most common retained optic for each model and show reflectance and vector-normalized results separately.

- 09a_primary_instrument_agreement.pdf summarizes signed bias and cross-scan RMSE across all 401 wavelength bands. The green boxes indicate variation between datasets that used the same instrument model and optic. Each box uses the 90th percentiles of absolute bias and RMSE from those reference pairs and is drawn when at least three pairs are available. Comparisons inside the box are candidates for pooling.
- 09b_primary_wavelength_agreement.pdf shows signed bias and cross-scan RMSE at each wavelength. Use it to see whether disagreement is concentrated in a narrow region or extends across the spectrum. Positive signed bias means the first model named in the comparison reads higher.

The same-model, same-optic reference describes agreement in this dataset. Choose pooling tolerances based on the wavelengths and level of error the intended analysis can accommodate.

## Transformation models

Future work. Use the agreement analyses above to identify which configurations can be pooled directly, which benefit from vector normalization, and which warrant a transfer model. Evaluate candidate models on held-out data using the same RMSE and signed-bias metrics, both across the full spectrum and by wavelength.
