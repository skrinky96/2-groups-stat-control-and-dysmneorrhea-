# 1) Load your data
file_path <- "~/Desktop/cd_data.csv"
if (!file.exists(file_path)) stop("Cannot find file: ", file_path)
df <- read.csv(file_path, check.names = TRUE, stringsAsFactors = FALSE)

# 2) Clean up column names so we never need back‐ticks
names(df) <- make.names(names(df))
# e.g. "HGS, kg"           → "HGS..kg"
#      "Leg strength, kg"  → "Leg.strength..kg"
#      "WB PhA"            → "WB.PhA"
#      "sWB lean, kg"      → "sWB.lean..kg"

# 3) Use your Gr column as the grouping factor
df$Group <- factor(df$Gr, levels = c("CTF", "DMF"))

# 4) Define your three glmnet formulas
f1 <- WB.PhA           ~ Group + Age + BMI + sVisceral.fat + Subcutaneous.fat + HGS..kg         + Leg.strength..kg + sWB.lean..kg
f2 <- HGS..kg          ~ Group + Age + BMI + sVisceral.fat + Subcutaneous.fat + sWB.lean..kg   + WB.PhA
f3 <- Leg.strength..kg ~ Group + Age + BMI + sVisceral.fat + Subcutaneous.fat + sWB.lean..kg   + WB.PhA

models <- list(PhA = f1, HGS = f2, Leg = f3)

# 5) Run cross‐validation + glmnet for each outcome
for (name in names(models)) {
  form   <- models[[name]]
  needed <- all.vars(form)
  
  # check that all needed columns exist
  missing <- setdiff(needed, names(df))
  if (length(missing)) {
    stop(sprintf("Model '%s' is missing columns: %s",
                 name, paste(missing, collapse = ", ")))
  }
  
  # subset to complete cases
  df_cmp <- df[complete.cases(df[, needed]), ]
  n      <- nrow(df_cmp)
  cat(sprintf("\n=== Outcome: %s (n = %d) ===\n", name, n))
  if (n < 3) {
    cat("  ✗ not enough data (need ≥3 complete rows) — skipping\n")
    next
  }
  
  for (alpha in c(1, 0.5)) {
    res    <- run_cv_glmnet(form, alpha, df_cmp)
    method <- if (alpha == 1) "LASSO" else "ElasticNet"
    cat(sprintf("%s (α=%.1f): λmin = %.4f   RMSE = %.3f   R² = %.3f\n",
                method, alpha, res$lambda.min, res$RMSE, res$Rsquared))
    
    nz       <- which(res$coefs[,1] != 0)
    df_coefs <- data.frame(
      term        = rownames(res$coefs)[nz],
      coefficient = res$coefs[nz,1]
    )
    print(df_coefs)
  }
}





### Save results for upper code
# … after you’ve defined `models` and loaded/cleaned `df` …

# 1) Prepare an empty container
all_results <- data.frame(
  Outcome     = character(),
  Model       = character(),
  Alpha       = numeric(),
  Lambda.min  = numeric(),
  RMSE        = numeric(),
  Rsquared    = numeric(),
  Term        = character(),
  Coefficient = numeric(),
  stringsAsFactors = FALSE
)

# 2) Run your loop, appending into all_results
for (name in names(models)) {
  form   <- models[[name]]
  needed <- all.vars(form)
  df_cmp <- df[complete.cases(df[, needed]), ]
  if (nrow(df_cmp) < 3) next
  
  for (alpha in c(1, 0.5)) {
    res    <- run_cv_glmnet(form, alpha, df_cmp)
    method <- if (alpha == 1) "LASSO" else "ElasticNet"
    
    nz <- which(res$coefs[,1] != 0)
    tmp <- data.frame(
      Outcome     = name,
      Model       = method,
      Alpha       = res$alpha,
      Lambda.min  = res$lambda.min,
      RMSE        = res$RMSE,
      Rsquared    = res$Rsquared,
      Term        = rownames(res$coefs)[nz],
      Coefficient = res$coefs[nz,1],
      stringsAsFactors = FALSE
    )
    all_results <- rbind(all_results, tmp)
  }
}

# 3) Write out to CSV on your Desktop
out_path <- "~/Desktop/glmnet_results.csv"
write.csv(all_results, file = out_path, row.names = FALSE)

cat("✅ Saved all LASSO & ElasticNet results to", out_path, "\n")















