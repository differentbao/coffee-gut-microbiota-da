# ================================================
# Multivariable Mendelian Randomization (MVMR) 
# using TwoSampleMR (English version)
# ================================================

# Load required package
library(TwoSampleMR)

# -------------------------------------------------
# Step 1: Extract instrument-exposure associations 
# for multiple exposures from local GWAS files
# -------------------------------------------------

# Provide a vector of file names for each exposure GWAS summary data
exposure_files <- c("exposure1.txt", "exposure2.txt")

exposure_dat <- mv_extract_exposures_local(
  filenames_exposure = exposure_files,
  sep = "\t",
  snp_col = "SNP",                # Column name for SNP identifier
  beta_col = "beta",               # Column for effect size
  se_col = "se",                   # Column for standard error
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "eaf",                 # Optional: effect allele frequency
  pval_col = "pval"                # Column for p-value
)

# -------------------------------------------------
# Step 2: Extract outcome data for the same SNPs
# -------------------------------------------------

# Use unique SNPs to avoid duplicates in outcome extraction
unique_snps <- unique(exposure_dat$SNP)

outcome_dat <- read_outcome_data(
  snps = unique_snps,
  filename = "outcome_summary.txt",  # Outcome GWAS file
  sep = "\t",
  snp_col = "SNP",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "eaf",
  pval_col = "pval"
)

# -------------------------------------------------
# Step 3: Harmonise exposure and outcome data
# -------------------------------------------------

mvdat <- mv_harmonise_data(exposure_dat, outcome_dat)

# -------------------------------------------------
# Step 4: Perform multivariable MR analysis
# -------------------------------------------------

res <- mv_multiple(mvdat)

# Convert results to odds ratios (if outcome is binary)
res_OR <- generate_odds_ratios(res$result)
print(res_OR)

# Save results
write.table(res_OR, file = "MVMR_results.txt", sep = "\t", 
            quote = FALSE, row.names = FALSE)

# -------------------------------------------------
# Step 5: Sensitivity analyses (recommended)
# -------------------------------------------------

