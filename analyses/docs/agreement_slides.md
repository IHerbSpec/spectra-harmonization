# Spectral agreement across measurement setups

Run from the repository root and select the Step 06 reflectance master CSV.

```r
source("analyses/auxiliary/08_agreement_figures.R")
out <- agreement_figures(file.choose())
```

The first run creates `analyses/config/agreement_figure_styles.csv`. Edit
`color`, `line_type` (1–6), `line_width`, or `alpha` by instrument and optic,
then rerun. Figures use the master CSV’s `configurationId` where setup identity matters.
Keep `setup_key_private.csv` internal because it maps configuration IDs to institutions and dataset IDs.

| Slide question | Purpose / goal | Main figure | Supplement |
| --- | --- | --- | --- |
| What are we comparing? | Show which materials each setup measured and distinguish repeat scans from differences among pieces. | `01_what_are_we_comparing` shows scan counts by indexed setup and material. | Individual reflectance panels for every material, with one thin line per scan and styles shared across identical instrument–optic configurations. |
| Which setups are close enough to pool? | Compare disagreement across individual scans with expected within-setup repeatability. | `02a_primary_instrument_agreement` compares the 13 selected primary configurations by instrument-model pair. Within-model pairs have separate trends for each model with sufficient observations, such as NaturaSpec / NaturaSpec and HR-1024i / HR-1024i. `02b_within_model_optic_agreement` compares different optics within a model and excludes WR-corrected entries. Each point is a configuration pair × material. The diagonal shows equal pRMSE. | See `pairwise_agreement.csv` for counts, signed bias, mean absolute bias and regional RMSE, and `pairwise_wavelength_curves.csv` for local differences. |
| Do setups differ in magnitude, shape, or both? | Distinguish overall scale differences from differences in relative reflectance across wavelengths. | `03_magnitude_and_shape` shows the larger-to-smaller vector norm ratio and spectral angle between setup mean spectra for every pair × material. | Use the PNT2 and TVK reflectance panels and the regional metrics to illustrate where differences occur. |

For magmac, phymac, and ravmad, setups measured different sections of the same
leaf that vary in vein content. The paint targets use the same paint on small
sanded canvases. Sanding and surface imperfections can affect reflectance.
Other targets are sections cut from the same parent material. Comparisons
match **material class** across setups and include differences among sections
or painted surfaces as well as measurement differences.

The agreement scatters compare empirical cross-scan pRMSE against the expected
repeatability pRMSE (both in reflectance percentage points) estimated from both sets of repeats. It requires at least
two scans per setup for the repeatability estimate. Points share scans and are
descriptive. Decide absolute bias and RMSE tolerances before labeling any pair
as suitable for pooling. The regional table uses VIS 400–695 nm, NIR
700–995 nm, and SWIR 1000–2400 nm.

For the two optics figures, see `optics_naturaspec` (including Ultra as a
distinct model) and `optics_svc` (HR-1024i). Each material gets a panel of
thin individual scans. These two figures color the lines by configuration and use `configurationId` in the legends. To show only
selected materials in these figures, use
`agreement_figures(file.choose(), optics_materials = c("pnt2", "tvk"))`.

Start with `00_material_repeatability` to identify consistent materials.
Rows are labeled by `configurationId`, and columns are material classes,
ordered by the median RMS repeat-scan SD across available configurations.
Each cell gives the RMS across wavelengths of the within-group scan SD in
reflectance percentage points. If a configuration has multiple dataset/kit
groups, the estimate pools their within-group variances by residual degrees
of freedom. Gray cells lack repeat scans. The ranking CSV reports how many
configurations contributed for each material. Low values indicate consistent
repeat scans under the observed setup and sampling protocol.

Figures 02a and 02b exclude pen-probe comparisons. Solid colored lines are
descriptive linear fits by comparison group, drawn over each group's observed
repeatability range. A group with fewer than three points or a constant
horizontal coordinate is marked by a diamond at its coordinate-wise medians.
The dashed diagonal marks equal pRMSE. Points can share configurations and
materials, so use the lines to read patterns rather than for inference.

For raw and vector-normalized agreement, run the two calls below with the same
master CSV. Each call creates its own output directory.

```r
raw <- agreement_figures(master, optics_materials = c("pnt2", "tvk", "ravmad-ad"))
vn <- agreement_figures(master, optics_materials = c("pnt2", "tvk", "ravmad-ad"),
                        vector_normalize = TRUE)
```

A master flagged `vector_normalized = TRUE` is also accepted. Reflectance
agreement uses pRMSE in reflectance percentage points. Normalized agreement
uses RMSE on the unit-vector scale. The diagonal is the expected agreement
from repeatability alone, and the Same optic fit uses the observed pairs
with the same instrument model and optic but distinct configuration IDs.
Numbered labels identify trends above their relevant baseline over at least
part of the observed range. The two optics relative-SD figures plot
100 × sample SD / mean by wavelength within each repeat group.

The relative SD panels overlay a bold dark cross-optic curve. At each
wavelength it is 100 × SD / mean across optic mean spectra within a model
and material. Setup means contribute equally to their configuration mean,
configuration means equally to their optic mean, and optic means equally
to the cross-optic curve. White-reference-corrected setups are excluded
from this curve. A model needs at least two optics for the material.
The curve is drawn above the repeat-scan traces and can fall below them.
The `*_cross_optic_sd.csv` tables record the curve and optic counts.
