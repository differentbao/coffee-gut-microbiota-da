# =====================================================
# Two-Sample Mendelian Randomization Analysis in R
# =====================================================

# ------------------------------
# 1. Install and load required packages
# ------------------------------
# Install packages if not already installed
# install.packages("TwoSampleMR")
# install.packages("MRPRESSO")   # for MR-PRESSO test
# install.packages("ggplot2")    # for plots

library(TwoSampleMR)
library(MRPRESSO)
library(ggplot2)

# ------------------------------
# 2. Data preparation
# ------------------------------


# Exposure data file should contain columns: SNP, beta, se, effect_allele, other_allele, pval, etc.
exposure_dat <- read_exposure_data(
  filename = "exposure_data.txt",
 sep = "\t",
 snp_col = "SNP",
 beta_col = "beta",
 se_col = "se",
 effect_allele_col = "effect_allele",  other_allele_col = "other_allele",
 pval_col = "pval"
)
# 
# Outcome data file (similar format)
outcome_dat <- read_outcome_data(
 filename = "outcome_data.txt",
   sep = "\t",
   snp_col = "SNP",
   beta_col = "beta",
   se_col = "se",
   effect_allele_col = "effect_allele",
   other_allele_col = "other_allele",
   pval_col = "pval"
 )

# ------------------------------
# 3. Harmonise data (align effect alleles)
# ------------------------------
dat <- harmonise_data(exposure_dat, outcome_dat)

# ------------------------------
# 4. Perform main Mendelian randomization analysis
# ------------------------------
res <- mr(dat)                # runs all default MR methods
print(res)

# Optionally, specify methods:
# res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))

# ------------------------------
# 5. Sensitivity analyses
# ------------------------------

# 5.1 Heterogeneity test (Cochran's Q)
heterogeneity <- mr_heterogeneity(dat)
print(heterogeneity)

# 5.2 Horizontal pleiotropy test (MR-Egger intercept)
pleiotropy <- mr_pleiotropy_test(dat)
print(pleiotropy)

# 5.3 MR-PRESSO (global test and outlier detection)
# Note: MRPRESSO requires the exposure and outcome to be numeric vectors; 
# a convenience function is available in the package.
presso_result <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                           SdOutcome = "se.outcome", SdExposure = "se.exposure",
                           OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = dat)
print(presso_result)

# 5.4 Leave-one-out analysis
res_loo <- mr_leaveoneout(dat)
mr_leaveoneout_plot(res_loo)

# ------------------------------
# 6. Visualization
# ------------------------------

# 6.1 Scatter plot of SNP effects and MR lines
p_scatter <- mr_scatter_plot(res, dat)
# Display the plot (if only one exposure-outcome pair)
if (!is.null(p_scatter)) print(p_scatter[[1]])

# 6.2 Forest plot of individual SNP causal estimates
res_single <- mr_singlesnp(dat)
p_forest <- mr_forest_plot(res_single)
if (!is.null(p_forest)) print(p_forest[[1]])

# 6.3 Funnel plot (for asymmetry assessment)
p_funnel <- mr_funnel_plot(res_single)
if (!is.null(p_funnel)) print(p_funnel[[1]])

# ------------------------------
# 7. Generate a full report (optional)
# ------------------------------
# This creates an HTML report with all results
mr_report(dat, output_path = "MR_analysis_report", study = "My MR Study")