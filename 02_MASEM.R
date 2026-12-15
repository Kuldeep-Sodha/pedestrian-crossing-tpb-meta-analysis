# ============================================================
# ONE-STAGE META-ANALYTIC STRUCTURAL EQUATION MODELLING (MASEM)
# TPB and pedestrian crossing behaviour
# Models 1, 2a, 2b and 3: manuscript Tables 5 and 6, Figure 5
# ============================================================

# 1. INSTALL AND LOAD PACKAGES
# Run once if the packages are not already installed:
rm(list = ls()) 

install.packages(c("OpenMx", "metaSEM", "semPlot",
                    "readxl", "writexl", "rstudioapi"))

library(OpenMx)
library(metaSEM)
library(semPlot)
library(readxl)
library(writexl)


# 2. IMPORT DATA AND SET OUTPUT FOLDER

# Keep Review.xlsx and this R script in the same folder.
# Find the folder containing this script (source, Rscript or RStudio).
script_file <- NULL

for (frame in sys.frames()) {
  if (is.character(frame$ofile) && length(frame$ofile) == 1) {
    script_file <- frame$ofile
  }
}

if (is.null(script_file)) {
  args <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(args) > 0) script_file <- sub("^--file=", "", args[1])
}

if (is.null(script_file) && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    script_file <- rstudioapi::getActiveDocumentContext()$path
  }
}

if (is.null(script_file) || !nzchar(script_file)) {
  stop("Save the R script and run it from RStudio or with source().")
}

output_path <- dirname(normalizePath(script_file, mustWork = TRUE))
Review <- read_excel(file.path(output_path, "Review.xlsx"), sheet = "meta analysis")

# Each row is an independent sample, with its sample size N and correlations.
# Missing correlations must remain NA, not zero.
# Use original Pearson r values (do not apply Fisher's z transformation).
# The current Excel sheet may use hyphens for correlation column names.
# Standardise column names within R to match the original MASEM scripts.
names(Review) <- gsub("-", "_", names(Review), fixed = TRUE)
if (anyDuplicated(names(Review))) stop("Duplicate column names in Review.xlsx.")
if (!"N" %in% names(Review)) stop("Review.xlsx must contain a sample-size column N.")
n <- as.numeric(Review$N)
if (any(!is.finite(n) | n <= 3)) stop("All sample sizes must be valid and greater than 3.")


# 3. SPECIFY THE FOUR STRUCTURAL MODELS
# lavaan syntax is used to specify regression paths ( ~ ) and covariances ( ~~ ).
# Exogenous variances are fixed to 1, as in the original models.


# Model 1: Original TPB

tpb.vars <- c("ATT", "SN", "PBC", "IN", "BH")

tpb_model <- '
  # Structural paths
  IN ~ ATT + SN + PBC
  BH ~ IN + PBC

  # Variances of exogenous variables
  ATT ~~ 1*ATT
  SN  ~~ 1*SN
  PBC ~~ 1*PBC

  # Correlations among exogenous variables
  ATT ~~ SN
  ATT ~~ PBC
  SN  ~~ PBC
'


# Model 2a: TPB with perceived risk (PR)

pr.vars <- c("ATT", "SN", "PBC", "PR", "IN", "BH")

pr_model <- '
  # Structural paths
  IN ~ ATT + SN + PBC + PR
  BH ~ IN + PBC

  # Variances of exogenous variables
  ATT ~~ 1*ATT
  SN  ~~ 1*SN
  PBC ~~ 1*PBC
  PR  ~~ 1*PR

  # Correlations among exogenous variables
  ATT ~~ SN
  ATT ~~ PBC
  ATT ~~ PR
  SN  ~~ PBC
  SN  ~~ PR
  PBC ~~ PR
'


# Model 2b: TPB with descriptive norms (DN)

dn.vars <- c("ATT", "SN", "PBC", "DN", "IN", "BH")

dn_model <- '
  # Structural paths
  IN ~ ATT + SN + PBC + DN
  BH ~ IN + PBC

  # Variances of exogenous variables
  ATT ~~ 1*ATT
  SN  ~~ 1*SN
  PBC ~~ 1*PBC
  DN  ~~ 1*DN

  # Correlations among exogenous variables
  ATT ~~ SN
  ATT ~~ PBC
  ATT ~~ DN
  SN  ~~ PBC
  SN  ~~ DN
  PBC ~~ DN
'


# Model 3: TPB with perceived risk and descriptive norms

final.vars <- c("ATT", "SN", "PBC", "PR", "DN", "IN", "BH")

final_model <- '
  # Structural paths
  IN ~ ATT + SN + PBC + PR + DN
  BH ~ IN + PBC

  # Variances of exogenous variables
  ATT ~~ 1*ATT
  SN  ~~ 1*SN
  PBC ~~ 1*PBC
  PR  ~~ 1*PR
  DN  ~~ 1*DN

  # Correlations among exogenous variables
  ATT ~~ SN
  ATT ~~ PBC
  ATT ~~ PR
  ATT ~~ DN
  SN  ~~ PBC
  SN  ~~ PR
  SN  ~~ DN
  PBC ~~ PR
  PBC ~~ DN
  PR  ~~ DN
'


# 4. PREPARE CORRELATION MATRICES FOR EACH MODEL

# The four models have different sets of observed variables.
# Use the same preparation procedure for each instead of repeating code.
model_variables <- list(
  "Model 1"  = tpb.vars,
  "Model 2a" = pr.vars,
  "Model 2b" = dn.vars,
  "Model 3"  = final.vars
)

model_syntax <- list(
  "Model 1"  = tpb_model,
  "Model 2a" = pr_model,
  "Model 2b" = dn_model,
  "Model 3"  = final_model
)

# One correlation matrix is created per independent sample.
# Study_ID is used for matrix names if present; otherwise use Excel row order.
record_names <- if ("Study_ID" %in% names(Review)) {
  make.unique(paste0("Study_", Review$Study_ID))
} else {
  paste0("Record_", seq_len(nrow(Review)))
}

# Cor2DataFrame prepares the correlations and their sampling covariance matrices.
# As in the original scripts, all input rows are passed to metaSEM and missing
# correlations are retained as NA. No complete-case restriction is applied.
MASEM_data <- list()
Correlation_availability <- data.frame()

for (model in names(model_variables)) {

  variables <- model_variables[[model]]
  pairs <- combn(variables, 2)

  # Find the Excel column for each correlation, allowing either pair order.
  # If neither column exists, the correlation remains missing.
  pair_columns <- rep(NA_character_, ncol(pairs))
  for (j in seq_len(ncol(pairs))) {
    forward <- paste(pairs[1, j], pairs[2, j], sep = "_")
    reverse <- paste(pairs[2, j], pairs[1, j], sep = "_")

    if (forward %in% names(Review)) {
      pair_columns[j] <- forward
    } else if (reverse %in% names(Review)) {
      pair_columns[j] <- reverse
    }

    values <- if (is.na(pair_columns[j])) rep(NA_real_, nrow(Review)) else
      as.numeric(Review[[pair_columns[j]]])

    if (any(!is.na(values) & (!is.finite(values) | abs(values) > 1))) {
      stop("Invalid correlation in ", model, ": ", forward)
    }

    Correlation_availability <- rbind(Correlation_availability, data.frame(
      Model = model, Correlation = forward, Excel_column = pair_columns[j],
      Records_with_r = sum(!is.na(values))
    ))
  }

  # Fill the correlation matrix for each independent sample.
  matrices <- vector("list", nrow(Review))

  for (i in seq_len(nrow(Review))) {

    R <- matrix(NA_real_, nrow = length(variables), ncol = length(variables),
                dimnames = list(variables, variables))
    diag(R) <- 1

    for (j in seq_len(ncol(pairs))) {
      column <- pair_columns[j]

      if (!is.na(column)) {
        r <- as.numeric(Review[[column]][i])
        R[pairs[1, j], pairs[2, j]] <- r
        R[pairs[2, j], pairs[1, j]] <- r
      }
    }

    matrices[[i]] <- R
  }

  names(matrices) <- record_names

  # Convert matrices to the format required by one-stage MASEM.
  MASEM_data[[model]] <- Cor2DataFrame(x = matrices, n = n,
                                       cor.analysis = TRUE)
}


# 5. RUN ONE-STAGE MASEM FOR THE FOUR MODELS

# RE.type = "Diag": estimate a separate random-effects variance for each
# correlation, with covariances among random effects fixed to zero.
# This is the one-stage approach, not two-stage MASEM (TSSEM).

MASEM_models <- list()

for (model in names(model_syntax)) {

  cat("\nFitting", model, "\n")

  # Convert the model syntax into the RAM representation used by OpenMx.
  RAM <- lavaan2RAM(model = model_syntax[[model]],
                   obs.variables = model_variables[[model]])

  MASEM_models[[model]] <- osmasem(
    model.name = gsub(" ", "_", model),
    RAM = RAM,
    RE.type = "Diag",
    data = MASEM_data[[model]],
    intervals.type = "z",
    run = TRUE
  )
}

# Original object names are retained for convenience.
basic_osmasem <- MASEM_models[["Model 1"]]
pr_osmasem    <- MASEM_models[["Model 2a"]]
dn_osmasem    <- MASEM_models[["Model 2b"]]
final_osmasem <- MASEM_models[["Model 3"]]


# 6. EXTRACT MODEL FIT (TABLE 5), PATH COEFFICIENTS AND R² (TABLE 6)

Table5 <- data.frame()
Table6_Paths <- data.frame()
Table6_R2 <- data.frame()
Exogenous_correlations <- data.frame()
Model_summaries <- list()

for (model in names(MASEM_models)) {

  fitted_model <- MASEM_models[[model]]
  variables <- model_variables[[model]]

  # OpenMx status 0 or 1 indicates an acceptable optimisation status.
  # Other status codes require checking before reporting the estimates.
  status <- fitted_model$mx.fit$output$status$code
  if (length(status) != 1) status <- NA_integer_
  if (is.na(status) || !status %in% c(0, 1)) {
    warning(model, ": check the OpenMx convergence status (", status, ").")
  }

  # Calculate fit indices and obtain the free parameter estimates.
  results <- summary(fitted_model, fitIndices = TRUE)
  Model_summaries[[model]] <- results
  print(results)

  # SRMR is calculated separately by metaSEM.
  SRMR <- osmasemSRMR(fitted_model)
  print(SRMR)
  if (is.list(SRMR)) SRMR <- SRMR$SRMR
  if (length(SRMR) > 1 && !is.null(names(SRMR))) SRMR <- SRMR["SRMR"]
  if (!is.numeric(SRMR) || length(SRMR) != 1) {
    warning("Check the SRMR output for ", model)
    SRMR <- NA_real_
  }

  # Extract chi-square, df, RMSEA and CFI from the OpenMx summary.
  # Keep NA if a fit index could not be calculated.
  fit_indices <- c(Chi = NA_real_, ChiDoF = NA_real_,
                   RMSEA = NA_real_, CFI = NA_real_)
  for (index in names(fit_indices)) {
    if (length(results[[index]]) == 1) fit_indices[index] <- results[[index]]
  }

  # Use the parameter-based AIC/BIC (the "par" column in OpenMx).
  AIC <- BIC <- NA_real_
  if (!is.null(results$informationCriteria)) {
    AIC <- results$informationCriteria["AIC:", "par"]
    BIC <- results$informationCriteria["BIC:", "par"]
  }

  Table5 <- rbind(Table5, data.frame(
    Model = model,
    Chi_square = unname(fit_indices["Chi"]),
    df = unname(fit_indices["ChiDoF"]),
    RMSEA = unname(fit_indices["RMSEA"]),
    SRMR = as.numeric(SRMR),
    CFI = unname(fit_indices["CFI"]),
    AIC = AIC,
    BIC = BIC,
    OpenMx_status = status
  ))

  # A0 contains regression paths; S0 contains exogenous covariances.
  # The coefficients are standardised because correlation matrices are analysed.
  parameters <- results$parameters
  paths <- parameters[parameters$matrix == "A0", ]
  correlations <- parameters[parameters$matrix == "S0" &
                               parameters$row != parameters$col, ]
  if (!nrow(paths) || !nrow(correlations))
    stop("Expected RAM path/correlation estimates not found for ", model, ". Check the summary.")

  # OpenMx identifies a regression as row (outcome), col (predictor).
  # The summary provides estimates, standard errors and z-test p-values.
  Table6_Paths <- rbind(Table6_Paths, data.frame(
    Model = model,
    Association = paste(paths$col, "->", paths$row),
    Beta = paths$Estimate,
    SE = paths$Std.Error,
    p = paths[["Pr(>|z|)"]]
  ))

  Exogenous_correlations <- rbind(Exogenous_correlations, data.frame(
    Model = model,
    Association = paste(correlations$col, "<->", correlations$row),
    r = correlations$Estimate,
    SE = correlations$Std.Error,
    p = correlations[["Pr(>|z|)"]]
  ))

  # R² = 1 minus the residual variance of each standardised outcome.
  # Match the position of IN and BH to the model's original variable order.
  residual_matrix <- mxEval(Smatrix, fitted_model$mx.fit)
  intention_position <- match("IN", variables)
  behaviour_position <- match("BH", variables)

  Table6_R2 <- rbind(Table6_R2, data.frame(
    Model = model,
    R2_Intention = 100 * (1 - residual_matrix[intention_position, intention_position]),
    R2_Behaviour = 100 * (1 - residual_matrix[behaviour_position, behaviour_position])
  ))

  # Export the original model plot as a vector PDF.
  pdf(file.path(output_path, paste0(gsub(" ", "_", model), "_MASEM.pdf")),
      width = 9, height = 6)
  tryCatch(plot(fitted_model),
           error = function(e) warning(conditionMessage(e)),
           finally = dev.off())
}

# Change in R² compared with Model 1, expressed in percentage points.
Table6_R2$Delta_R2_Intention <- Table6_R2$R2_Intention - Table6_R2$R2_Intention[1]
Table6_R2$Delta_R2_Behaviour <- Table6_R2$R2_Behaviour - Table6_R2$R2_Behaviour[1]

print(Table5)
print(Table6_Paths)
print(Table6_R2)
print(Exogenous_correlations)

# AIC/BIC are reported as calculated for each model, as in the original paper.
# The four models use different observed correlation vectors. Do not conduct
# likelihood-ratio anova() comparisons across them or use their AIC/BIC as
# a formal comparison of models fitted to identical observed data.


# 7. EXPORT RESULTS

# All results are saved alongside this script and Review.xlsx.
# Numeric values are kept at full precision for reproducibility.
write_xlsx(list(
  Table5_Model_fit = Table5,
  Table6_Paths = Table6_Paths,
  Table6_R2 = Table6_R2,
  Exogenous_correlations = Exogenous_correlations,
  Correlation_availability = Correlation_availability
), file.path(output_path, "MASEM_results.xlsx"))

# Save the fitted objects so they can be reopened without refitting.
saveRDS(MASEM_models, file.path(output_path, "MASEM_models.rds"))

# Save full model summaries and package versions.
writeLines(capture.output({
  for (model in names(Model_summaries)) {
    cat("\n", model, "\n")
    print(Model_summaries[[model]])
  }
  cat("\nR2 and changes in R2 (percentage points)\n")
  print(Table6_R2)
  cat("\nModel fit including SRMR\n")
  print(Table5)
  cat("\nSession information\n")
  print(sessionInfo())
}), file.path(output_path, "MASEM_model_summaries.txt"))

cat("\nMASEM results saved to:", output_path, "\n")
