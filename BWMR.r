# =============================================================================
# Complete BWMR (Bayesian Weighted Mendelian Randomization) Analysis
# Using Local Summary-Level Data
# =============================================================================

# This script demonstrates how to perform BWMR using harmonized summary-level
# GWAS data from local files. It includes data loading, quality control,
# BWMR estimation, result extraction, visualization, and saving.

# -----------------------------------------------------------------------------
# 1. Install and load required packages
# -----------------------------------------------------------------------------

# Install BWMR if not already installed
# install.packages("BWMR")

library(BWMR)

# Optional: for additional data manipulation (not required for core BWMR)
# library(dplyr)

# -----------------------------------------------------------------------------
# 2. Load and prepare data from local harmonized files
# -----------------------------------------------------------------------------

# BWMR requires four numeric vectors of equal length:
#   beta.exposure : SNP effects on the exposure
#   se.exposure   : standard errors of beta.exposure
#   beta.outcome  : SNP effects on the outcome
#   se.outcome    : standard errors of beta.outcome
#
# The SNPs must already be harmonized (effect alleles aligned between exposure
# and outcome). The data should be in a tab-separated file with at least the
# following columns:
#   SNP, beta_exp, se_exp, beta_out, se_out
# Adjust column names to match your file.

# Define file path (replace with your actual file path)
file_path <- "your_harmonized_data.txt"

# Read the data
data <- read.table(file_path, header = TRUE, stringsAsFactors = FALSE, sep = "\t")

# Check column names and data structure
# names(data)

# Extract the required vectors (adjust column names as needed)
beta.exposure <- data$beta_exp
beta.outcome  <- data$beta_out
se.exposure   <- data$se_exp
se.outcome    <- data$se_out

# Remove any rows with missing values (BWMR does not accept NA)
keep <- complete.cases(beta.exposure, beta.outcome, se.exposure, se.outcome)
beta.exposure <- beta.exposure[keep]
beta.outcome  <- beta.outcome[keep]
se.exposure   <- se.exposure[keep]
se.outcome    <- se.outcome[keep]

# Optional: remove SNPs with extreme standard errors (e.g., se > 1) if desired
# keep <- se.exposure < 1 & se.outcome < 1
# beta.exposure <- beta.exposure[keep]
# beta.outcome  <- beta.outcome[keep]
# se.exposure   <- se.exposure[keep]
# se.outcome    <- se.outcome[keep]

# Check the number of SNPs after cleaning
cat("Number of SNPs used:", length(beta.exposure), "\n")

# Ensure that all vectors are numeric
stopifnot(is.numeric(beta.exposure), is.numeric(beta.outcome),
          is.numeric(se.exposure), is.numeric(se.outcome))

# -----------------------------------------------------------------------------
# 3. Perform BWMR analysis
# -----------------------------------------------------------------------------

# Run BWMR with default settings
result <- BWMR(beta.exposure = beta.exposure,
               beta.outcome  = beta.outcome,
               se.exposure   = se.exposure,
               se.outcome    = se.outcome)

# -----------------------------------------------------------------------------
# 4. Extract and display results
# -----------------------------------------------------------------------------

# Print a summary of the BWMR fit
summary(result)

# Extract key estimates
causal_estimate <- result$causal_estimate
causal_se       <- result$causal_se
causal_pval     <- result$causal_pvalue
causal_ci       <- result$causal_CI   # 95% confidence interval

cat("\n===== BWMR Results =====\n")
cat("Causal estimate (beta):", causal_estimate, "\n")
cat("Standard error:", causal_se, "\n")
cat("95% CI:", causal_ci[1], "-", causal_ci[2], "\n")
cat("P-value:", causal_pval, "\n")

# If the outcome is binary, convert to odds ratio (OR)
OR <- exp(causal_estimate)
OR_lower <- exp(causal_ci[1])
OR_upper <- exp(causal_ci[2])
cat("\nOdds ratio (OR):", OR, "\n")
cat("95% CI for OR:", OR_lower, "-", OR_upper, "\n")

# -----------------------------------------------------------------------------
# 5. Visualization
# -----------------------------------------------------------------------------

# BWMR includes a built-in plot function showing the weighted regression line
# and the IVW line for comparison.
plot(result)

# To save the plot to a file (uncomment and modify as needed):
# pdf("BWMR_plot.pdf", width = 6, height = 5)
# plot(result)
# dev.off()

# -----------------------------------------------------------------------------
# 6. (Optional) Additional sensitivity checks
# -----------------------------------------------------------------------------

# Although BWMR itself is robust to pleiotropy, you may want to compare with
# other MR methods. This would require the TwoSampleMR package and harmonized
# data. If you have the data in the required format, you could run:
#
# library(TwoSampleMR)
# # Convert your data to the TwoSampleMR format and run mr()
#
# For simplicity, this section is omitted here.

# -----------------------------------------------------------------------------
# 7. Save results to a file
# -----------------------------------------------------------------------------

# Create a data frame with the main results
results_df <- data.frame(
  Method = "BWMR",
  Estimate = causal_estimate,
  SE = causal_se,
  CI_lower = causal_ci[1],
  CI_upper = causal_ci[2],
  P_value = causal_pval
)

# Write to a text file
output_file <- "BWMR_results.txt"
write.table(results_df, file = output_file, sep = "\t", 
            row.names = FALSE, quote = FALSE)

cat("\nResults saved to", output_file, "\n")