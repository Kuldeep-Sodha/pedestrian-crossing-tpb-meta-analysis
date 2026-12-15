# ============================================================
# TPB META-ANALYSIS OF PEDESTRIAN CROSSING BEHAVIOUR
# Manuscript and supplementary material (excluding MASEM,
# quality appraisal and descriptive study characteristics)
# ============================================================

# 1. INSTALL AND LOAD PACKAGES
# Install once if these packages are not already installed:
# install.packages(c("metafor", "readxl", "dplyr", "writexl", "rstudioapi"))
rm(list = ls()) 
library(metafor)
library(readxl)
library(dplyr)
library(writexl)


# 2. IMPORT DATA AND SET OUTPUT FOLDER

# Find the folder containing this saved R script.
# Works when the script is sourced, run with Rscript, or run in RStudio.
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

# Read the workbook from the script folder and save all outputs there.
output_path <- dirname(normalizePath(script_file, mustWork = TRUE))
Review <- read_excel(file.path(output_path, "Review.xlsx"), sheet = "meta analysis")

# Excel column names must match the association names below.
associations <- c("ATT-IN", "SN-IN", "PBC-IN", "PBC-BH", "IN-BH", "PB-IN",
                  "PR-IN", "DN-IN", "PN-IN", "AE-IN", "CT-IN", "SI-IN")

cat_moderators <- c("Behaviour_Type", "Region", "Population", "Age_Group_Type")
cont_moderators <- c("Female_Proportion", "Mean_Age")

# Minimum of three independent effect sizes for a pooled estimate.
min_k <- 3
required <- c("Title", "Year", "Authors", "N", "Behaviour_Type", "Beta_Derived",
              associations, cat_moderators, cont_moderators)
if (any(!required %in% names(Review))) {
  stop("Missing columns: ", paste(setdiff(required, names(Review)), collapse = ", "))
}


# 3. PREPARE DATA

# A publication may contain several independent samples.
# Study_ID identifies the publication; each row is an effect-size record.
Review$Study_ID <- paste(tolower(trimws(Review$Title)), Review$Year, sep = " | ")
Review$N <- as.numeric(Review$N)

# Only the three specified behaviours are included in the behaviour analyses.
# Other contexts (e.g. AV studies) remain in the overall meta-analysis.
Review$Behaviour_Type <- trimws(as.character(Review$Behaviour_Type))
behaviours <- c("Alcohol", "Distraction", "Violation")
other_behaviours <- setdiff(unique(na.omit(Review$Behaviour_Type)), behaviours)
if (length(other_behaviours) > 0) {
  message("Excluded from behaviour analyses only: ",
          paste(other_behaviours, collapse = ", "),
          ". Check spelling/coding if unexpected.")
}
Review$Behaviour_Type[!Review$Behaviour_Type %in% behaviours] <- NA

# Moderator values are study/sample characteristics.
# Female_Proportion is measured in percentage points (0–100), not 0–1.
for (moderator in cat_moderators) {
  Review[[moderator]] <- trimws(as.character(Review[[moderator]]))
  Review[[moderator]][Review[[moderator]] == ""] <- NA
}
for (moderator in cont_moderators) {
  Review[[moderator]] <- as.numeric(gsub("%", "", Review[[moderator]], fixed = TRUE))
}
female <- Review$Female_Proportion
if (any(female < 0 | female > 100, na.rm = TRUE)) stop("Check Female_Proportion coding.")
if (any(is.finite(female)) && max(female, na.rm = TRUE) <= 1) {
  warning("Female_Proportion may be in 0–1 units. Check and convert to percentages if required.")
}

# Beta_Derived is already coded in Excel: TRUE/FALSE or numeric 1/0.
Review$Beta_Derived <- as.logical(Review$Beta_Derived)

# Prepare the data separately for each association.
# Fisher's z and its sampling variance are calculated only once.
# All subsequent analyses use these same eligible records.
meta_data <- list()

for (association in associations) {

  r <- as.numeric(Review[[association]])

  valid <- !is.na(r) & is.finite(r) & abs(r) < 1 &
           !is.na(Review$N) & is.finite(Review$N) & Review$N > 3
  d <- Review[valid, ]
  d$r <- r[valid]

  if (any(!is.na(r) & !valid)) {
    warning(association, ": invalid r or N records excluded.")
  }
  if (any(is.na(d$Title) | trimws(d$Title) == "" | is.na(d$Year))) {
    stop("Missing study identity for ", association)
  }

  if (nrow(d) > 0) {
    d <- escalc(measure = "ZCOR", ri = d$r, ni = d$N, data = d)
  } else {
    d$yi <- numeric(0)
    d$vi <- numeric(0)
  }

  meta_data[[association]] <- d
}


# 4. A REUSABLE FUNCTION FOR RANDOM-EFFECTS META-ANALYSIS
# The same REML method is used for the main, subgroup and sensitivity analyses.
# This avoids repeating the same calculations throughout the script.
# Retain full precision; round only when reporting the results.

run_meta <- function(d, minimum = min_k) {

  result <- data.frame(
    n = sum(d$N),
    k_studies = length(unique(d$Study_ID)),
    k_effect_sizes = nrow(d),
    r_plus = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    p = NA_real_,
    Q = NA_real_,
    Q_p = NA_real_,
    I2 = NA_real_,
    tau2 = NA_real_,
    Status = "Insufficient effect sizes"
  )

  if (nrow(d) < minimum) return(list(model = NULL, results = result))

  model <- tryCatch(rma(yi, vi, data = d, method = "REML"),
                    error = function(e) {
                      warning(conditionMessage(e))
                      NULL
                    })

  if (is.null(model)) {
    result$Status <- "Model failed"
    return(list(model = NULL, results = result))
  }

  # Back-transform Fisher's z to Pearson's r.
  pred <- predict(model, transf = transf.ztor)

  result$r_plus <- pred$pred
  result$CI_lower <- pred$ci.lb
  result$CI_upper <- pred$ci.ub
  result$p <- model$pval
  result$Q <- model$QE
  result$Q_p <- model$QEp
  result$I2 <- model$I2
  result$tau2 <- model$tau2
  result$Status <- "Estimated"

  return(list(model = model, results = result))
}


# 5. OVERALL META-ANALYSIS (TABLE 3)

Table3 <- data.frame()
models <- list()

for (association in names(meta_data)) {
  analysis <- run_meta(meta_data[[association]])
  models[association] <- list(analysis$model)
  Table3 <- bind_rows(Table3, cbind(Association = association, analysis$results))
}

# Cohen's classification is based on the absolute magnitude of r.
Table3$Effect_size <- cut(abs(Table3$r_plus),
                          breaks = c(0, 0.10, 0.30, 0.50, Inf),
                          labels = c("Negligible", "Small", "Medium", "Large"),
                          right = FALSE)

print(Table3)


# 6. BEHAVIOUR-SPECIFIC META-ANALYSIS (TABLE 4)

# Fit a separate random-effects model for each behaviour, with its own I².
# A study may contribute several independent effect sizes.
# Even if only one behaviour has sufficient data, its result is retained.

Table4 <- data.frame()

for (association in names(meta_data)) {
  d <- meta_data[[association]]

  for (behaviour in behaviours) {
    subgroup <- d[which(d$Behaviour_Type == behaviour), ]
    analysis <- run_meta(subgroup)

    Table4 <- bind_rows(Table4,
                        cbind(Association = association,
                              Behaviour = behaviour, analysis$results))
  }
}

print(Table4)


# 7. PUBLICATION BIAS / FUNNEL PLOT ASYMMETRY (SECTION 2.1)

# Test associations with at least 10 unique studies.
# Non-significant tests do not establish the absence of publication bias.
# model = "rma" is the random-effects Egger-type test;
# model = "lm" is the classical Egger test.

Publication_bias <- data.frame()

for (association in names(meta_data)) {
  d <- meta_data[[association]]
  model <- models[[association]]

  bias <- data.frame(Association = association,
                     k_studies = length(unique(d$Study_ID)),
                     k_effect_sizes = nrow(d), Egger_z = NA_real_,
                     Egger_p = NA_real_, Kendall_tau = NA_real_, Rank_p = NA_real_,
                     Status = "Not tested")

  if (bias$k_studies >= 10 && !is.null(model)) {
    egger <- tryCatch(regtest(model, model = "rma", predictor = "sei"),
                      error = function(e) { warning(conditionMessage(e)); NULL })
    rank <- tryCatch(ranktest(model),
                     error = function(e) { warning(conditionMessage(e)); NULL })

    if (!is.null(egger)) {
      bias$Egger_z <- egger$zval
      bias$Egger_p <- egger$pval
    }
    if (!is.null(rank)) {
      bias$Kendall_tau <- rank$tau
      bias$Rank_p <- rank$pval
    }

    bias$Status <- if (is.null(egger) || is.null(rank)) "Test failed" else "Tested"

    png(file.path(output_path, paste0("Funnel_", association, ".png")),
        width = 7, height = 6, units = "in", res = 300)
    tryCatch(funnel(model, xlab = "Fisher's z", main = association),
             error = function(e) warning(conditionMessage(e)), finally = dev.off())
  }

  Publication_bias <- bind_rows(Publication_bias, bias)
}

print(Publication_bias)


# 8. CATEGORICAL MODERATOR ANALYSIS (TABLE S1(a))

# The model with an intercept tests differences between categories (QM).
# The model without an intercept estimates the pooled r for each category.
# These estimates share a residual tau²; Table 4 uses separate subgroup fits.
# Sparse groups are retained in moderator models but should be interpreted cautiously.

S1a <- data.frame()

for (association in names(meta_data)) {

  for (moderator in cat_moderators) {

    d <- meta_data[[association]]
    d <- d[!is.na(d[[moderator]]), ]
    d$Group <- factor(d[[moderator]])

    if (nrow(d) < min_k || nlevels(d$Group) < 2 ||
        nrow(d) <= nlevels(d$Group)) next

    test <- tryCatch(rma(yi, vi, mods = ~ Group, data = d, method = "REML"),
                     error = function(e) { warning(conditionMessage(e)); NULL })
    estimates <- tryCatch(rma(yi, vi, mods = ~ 0 + Group, data = d, method = "REML"),
                          error = function(e) { warning(conditionMessage(e)); NULL })

    if (is.null(test) || is.null(estimates)) next

    groups <- levels(d$Group)
    for (i in seq_along(groups)) {
      subgroup <- d[d$Group == groups[i], ]

      S1a <- bind_rows(S1a, data.frame(
        Association = association,
        Moderator = moderator,
        QM = test$QM,
        df = test$m,
        p = test$QMp,
        Subgroup = groups[i],
        r_plus = transf.ztor(coef(estimates)[i]),
        CI_lower = transf.ztor(estimates$ci.lb[i]),
        CI_upper = transf.ztor(estimates$ci.ub[i]),
        n = sum(subgroup$N),
        k_studies = length(unique(subgroup$Study_ID)),
        k_effect_sizes = nrow(subgroup)
      ))
    }
  }
}

print(S1a)


# 9. CONTINUOUS MODERATOR ANALYSIS (TABLE S1(b))

# Slopes are the change in Fisher's z per one-unit increase in the moderator.
# Female proportion: per percentage point; mean age: per year.

S1b <- data.frame()

for (association in names(meta_data)) {

  for (moderator in cont_moderators) {

    d <- meta_data[[association]]
    d <- d[is.finite(d[[moderator]]), ]
    if (nrow(d) < min_k || length(unique(d[[moderator]])) < 2) next

    model <- tryCatch(rma(yi, vi, mods = reformulate(moderator),
                          data = d, method = "REML"),
                      error = function(e) { warning(conditionMessage(e)); NULL })
    if (is.null(model)) next

    S1b <- bind_rows(S1b, data.frame(
      Association = association, Moderator = moderator,
      k_studies = length(unique(d$Study_ID)), k_effect_sizes = nrow(d),
      QM = model$QM, df = model$m, p = model$QMp,
      Slope = coef(model)[2], SE = model$se[2], Slope_p = model$pval[2]
    ))

    # Bubble plot of the meta-regression.
    png(file.path(output_path, paste0("Bubble_", association, "_", moderator, ".png")),
        width = 8, height = 6, units = "in", res = 300)
    tryCatch(regplot(model, mod = moderator, xlab = moderator,
                     ylab = "Fisher's z", main = association),
             error = function(e) warning(conditionMessage(e)), finally = dev.off())
  }
}

print(S1b)


# 10. LEAVE-ONE-STUDY-OUT ANALYSIS (TABLES S2(a) AND S2(b))

# Remove all records from the same publication together.
# Diagnostic refits can use two remaining effect sizes, as in the original code.
# Influential = absolute change > 0.05 OR a change in significance at p = 0.05.

LOO <- data.frame()
S2a <- data.frame()

for (association in names(meta_data)) {

  d <- meta_data[[association]]
  full <- Table3[Table3$Association == association, ]
  if (is.na(full$r_plus)) next

  loo <- data.frame()

  for (study in unique(d$Study_ID)) {

    removed <- d[d$Study_ID == study, ]
    retained <- d[d$Study_ID != study, ]
    result <- run_meta(retained, minimum = 2)$results
    shift <- abs(result$r_plus - full$r_plus)
    sig_changed <- (result$p < 0.05) != (full$p < 0.05)

    loo <- bind_rows(loo, cbind(
      Association = association,
      Study = paste(removed$Authors[1], removed$Year[1]),
      Study_ID = study,
      Effects_removed = nrow(removed),
      Full_r = full$r_plus, Full_p = full$p,
      result,
      Delta_r = shift,
      Significance_changed = sig_changed,
      Influential = shift > 0.05 | sig_changed
    ))
  }

  LOO <- bind_rows(LOO, loo)
  valid <- loo[!is.na(loo$r_plus), ]

  S2a <- bind_rows(S2a, data.frame(
    Association = association,
    Overall_r = full$r_plus, CI_lower = full$CI_lower, CI_upper = full$CI_upper,
    Minimum_r = if (nrow(valid)) min(valid$r_plus) else NA_real_,
    Maximum_r = if (nrow(valid)) max(valid$r_plus) else NA_real_,
    Max_Delta_r = if (nrow(valid)) max(valid$Delta_r) else NA_real_,
    Studies_tested = nrow(valid),
    Significance_changes = sum(valid$Significance_changed, na.rm = TRUE)
  ))
}

# Table S2(b): only influential publication exclusions.
S2b <- if (nrow(LOO)) LOO[which(LOO$Influential), ] else data.frame()

print(S2a)
print(S2b)


# 11. SMALL-SAMPLE AND HIGH-CONCERN STUDY SENSITIVITY (TABLE S2(c))

# Compare each sensitivity analysis against the SAME Table 3 baseline.
# Sample size cut-offs apply to independent sample records, as in R2.

S2c <- data.frame()

# Identify the specified high-concern publication by author and year.
suo <- unique(Review$Study_ID[which(grepl("\\bSuo\\b", Review$Authors,
                                          ignore.case = TRUE) & Review$Year == 2016)])
if (length(suo) != 1) {
  warning("Could not uniquely identify Suo & Zhang (2016). Check author/year.")
}

for (association in names(meta_data)) {

  d <- meta_data[[association]]
  full <- Table3[Table3$Association == association, ]

  # Define the three exclusion scenarios.
  samples <- list("N >= 100" = d[d$N >= 100, ],
                  "N >= 200" = d[d$N >= 200, ])

  if (length(suo) == 1) {
    samples[["Exclude Suo & Zhang (2016)"]] <- d[!d$Study_ID %in% suo, ]
  }

  for (scenario in names(samples)) {

    result <- run_meta(samples[[scenario]])$results

    S2c <- bind_rows(S2c, cbind(
      Association = association, Scenario = scenario,
      Full_studies = full$k_studies, Full_effect_sizes = full$k_effect_sizes,
      Full_r = full$r_plus, Full_p = full$p, Full_I2 = full$I2,
      result,
      Delta_r = abs(result$r_plus - full$r_plus),
      Significance_changed = (result$p < 0.05) != (full$p < 0.05)
    ))
  }
}

print(S2c)


# 12. EXCLUDING BETA-DERIVED CORRELATIONS (TABLE S2(d))

# The effect sizes in Review.xlsx are already correlations.
# Do not convert beta coefficients a second time.
# Exclude only the records flagged as beta-derived and retain direct r values.

S2d <- data.frame()
Beta_records <- data.frame()

for (association in names(meta_data)) {

  d <- meta_data[[association]]
  full <- Table3[Table3$Association == association, ]

  if (anyNA(d$Beta_Derived)) {
    warning("Check beta-derived flags for ", association, "; analysis skipped.")
    next
  }

  beta <- d[d$Beta_Derived, ]
  retained <- d[!d$Beta_Derived, ]
  if (nrow(beta) == 0) next

  # Audit the exact values excluded.
  Beta_records <- bind_rows(Beta_records, data.frame(
    Association = association, Authors = beta$Authors, Year = beta$Year,
    Title = beta$Title, N = beta$N, r = beta$r
  ))

  result <- run_meta(retained)$results

  S2d <- bind_rows(S2d, cbind(
    Association = association,
    Full_studies = full$k_studies, Full_effect_sizes = full$k_effect_sizes,
    Beta_derived_studies = length(unique(beta$Study_ID)),
    Beta_derived_effect_sizes = nrow(beta),
    Full_r = full$r_plus, Full_p = full$p, Full_I2 = full$I2,
    result,
    Delta_r = abs(result$r_plus - full$r_plus),
    Direction_changed = sign(result$r_plus) != sign(full$r_plus),
    Significance_changed = (result$p < 0.05) != (full$p < 0.05)
  ))
}

print(S2d)


# 13. INFLUENCE DIAGNOSTIC PLOTS (SUPPLEMENTARY FIGURE S2)

# The supplementary figure contains associations with >6 effect sizes.
# These are record-level influence diagnostics, unlike study-level LOO above.

for (association in names(models)) {

  model <- models[[association]]
  if (is.null(model) || model$k <= 6) next

  inf <- tryCatch(influence(model),
                   error = function(e) { warning(conditionMessage(e)); NULL })
  if (is.null(inf)) next

  png(file.path(output_path, paste0("Influence_", association, ".png")),
      width = 10, height = 12, units = "in", res = 300)
  tryCatch(plot(inf), error = function(e) warning(conditionMessage(e)),
           finally = dev.off())
}


# 14. EXPORT RESULTS TO EXCEL

# Each worksheet corresponds to a manuscript or supplementary table.
# Empty results are labelled rather than silently omitted.
results <- list(
  Table3 = Table3,
  Table4 = Table4,
  Publication_bias = Publication_bias,
  S1a_Categorical = S1a,
  S1b_Continuous = S1b,
  S2a_LOO_summary = S2a,
  S2b_Influential = S2b,
  S2c_Sensitivity = S2c,
  S2d_Beta_exclusion = S2d,
  LOO_details = LOO,
  Beta_records_excluded = Beta_records
)

for (name in names(results)) {
  if (nrow(results[[name]]) == 0) {
    results[[name]] <- data.frame(Status = "No eligible results")
  }
}

write_xlsx(results, file.path(output_path, "Meta_analysis_results_R3.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(output_path, "R_session_info.txt"))

cat("\nResults exported to:", output_path, "\n")
