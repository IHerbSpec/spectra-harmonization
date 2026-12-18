# Load the paired analysis-ready tables and group scans by machine, material and common optic.
source("analyses/auxiliary/workflow.R")
source("analyses/auxiliary/agreement_workflow.R")
profiles <- do.call(rbind, machine_profiles(read_analysis_data(), statistic = "median"))

# Render a paired reflectance and vector-normalized figure for every material.
profiles$value[profiles$scale == "reflectance"] <- 100 * profiles$value[profiles$scale == "reflectance"]
write_profile_report(profiles, "06_median_spectra_by_material", "Machine medians",
                     c(reflectance = "Reflectance (%)", vn = "Unit-vector amplitude"),
                     question = agreement_question(6),
                     subtitle = "Each line is one dataset colored by its instrument and optic type.", color_by_optic = TRUE)
