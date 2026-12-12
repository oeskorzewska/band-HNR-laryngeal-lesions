# =============================================================================
# run_lme.R - Linear mixed-effects models: does the change across repeated
#             productions of /a/ depend on the diagnosis?
#
# One model per feature:
#   value ~ diagnosis * repetition + sex + (1 | patient)
#     sex        = fixed effect (M / F); EMMs are averaged over sex with equal weights
#     diagnosis  = Benign / Dysplasia / Cancer
#     repetition = production 1, 2, 3 (factor: no assumption of a linear trend)
#
# Outputs per feature:
#   - type III F test of the diagnosis x repetition interaction (Satterthwaite df)
#   - estimated marginal means (EMMs) per group and production
#   - change 1->2, 2->3, 1->3 within each group
#   - pairwise group contrasts of these changes (difference in change)
#   - full model output (anova, coefficients, random effects, fit, R2 of Nakagawa & Schielzeth)
# Multiple testing: Benjamini-Hochberg FDR within each family, i.e. one test (one contrast
# x transition) across all features of a feature set.
#
# Feature sets:
#   "hnr"      - band HNR features      data/features/hnr_segments.csv -> results/lme_hnr/
#   "standard" - jitter, shimmer, CPPS  data/features/praat_voice.csv  -> results/lme_standard/
#                Jitter and shimmer (%) are log10-transformed (right-skewed, residual variance
#                increasing with the mean). Same segments as the HNR analysis (qc == "ok").
#
# Input (relative to the repository root):
#   data/features/hnr_segments.csv  (matlab/run_03_features.m)
#   data/features/praat_voice.csv   (python/extract_voice_praat.py)
#   data/interim/patients.csv       (matlab/run_02_diagnoses.m)
#
# Run from the repository root:  Rscript R/run_lme.R
# =============================================================================

suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans); library(openxlsx)
})
emm_options(lmer.df = "satterthwaite")
options(contrasts = c("contr.sum", "contr.poly"))   # sum-to-zero coding for type III tests

FEATURE_SETS <- c("hnr", "standard")
ALPHA  <- 0.05
GROUPS <- c("Benign", "Dysplasia", "Cancer")

# repository root = folder above R/ (works with Rscript and with Source in RStudio)
find_root <- function() {
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA)
  if (is.na(f)) {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) f <- normalizePath(sub("^--file=", "", a))
  }
  if (!is.na(f)) dirname(dirname(f)) else getwd()
}
ROOT <- find_root()

# contrasts over (Benign, Dysplasia, Cancer) and transitions over productions (1, 2, 3)
CONTRASTS <- list("Cancer - Benign"    = c(-1, 0, 1),
                  "Dysplasia - Benign" = c(-1, 1, 0),
                  "Cancer - Dysplasia" = c(0, -1, 1))
STEPS <- list("1->2" = c(-1, 1, 0), "2->3" = c(0, -1, 1), "1->3" = c(-1, 0, 1))

# ---- data -------------------------------------------------------------------
load_data <- function(set) {
  seg <- read.csv(file.path(ROOT, "data", "features", "hnr_segments.csv"), stringsAsFactors = FALSE)
  pat <- read.csv(file.path(ROOT, "data", "interim", "patients.csv"), stringsAsFactors = FALSE,
                  colClasses = c(diagnosis = "character", sex = "character"))
  pat$included <- toupper(as.character(pat$included)) %in% c("1", "TRUE")
  pat <- pat[pat$included, c("patient_num", "diagnosis", "sex")]
  stopifnot(all(pat$diagnosis %in% GROUPS), all(pat$sex %in% c("M", "F")))

  seg <- seg[seg$qc == "ok", ]
  if (set == "standard") {
    pr <- read.csv(file.path(ROOT, "data", "features", "praat_voice.csv"), stringsAsFactors = FALSE)
    logf <- c("jitter_local", "jitter_rap", "jitter_ppq5", "shimmer_local", "shimmer_apq3", "shimmer_apq5")
    for (v in logf) pr[[paste0(v, "_log")]] <- log10(100 * pr[[v]])    # log10(%)
    features <- c(paste0(logf, "_log"), "shimmer_localdB", "CPPS")
    seg <- merge(seg[c("patient_num", "patient_id", "segment_index")],
                 pr[c("patient_num", "segment_index", features)], by = c("patient_num", "segment_index"))
  } else {
    features <- grep("^HNR_", names(seg), value = TRUE)
    seg <- seg[c("patient_num", "patient_id", "segment_index", features)]
  }
  # a band narrower than F0 contains no harmonic -> HNR = -Inf; treated as missing
  seg[features] <- lapply(seg[features], function(x) { x[!is.finite(x)] <- NA; x })

  d <- merge(seg, pat, by = "patient_num")                # only included patients
  d$diagnosis  <- factor(d$diagnosis, levels = GROUPS)
  d$sex        <- factor(d$sex, levels = c("M", "F"))
  d$patient    <- factor(d$patient_id)
  d$repetition <- factor(d$segment_index, levels = 1:3)
  stopifnot(!anyNA(d$repetition))
  list(d = d, features = features)
}

# ---- helpers ----------------------------------------------------------------
bh_by <- function(p, by) {                       
  q <- rep(NA_real_, length(p))
  for (b in unique(by)) { i <- by == b; q[i] <- p.adjust(p[i], method = "BH") }
  q
}
raw <- function(x) as.data.frame(summary(x, infer = c(TRUE, TRUE)))
add_feature <- function(df, f) cbind(feature = f, df, row.names = NULL)

r2_nakagawa <- function(m) {
  vf <- var(as.vector(getME(m, "X") %*% fixef(m)))
  vc <- as.data.frame(VarCorr(m))
  vr <- sum(vc$vcov[vc$grp != "Residual"]); ve <- vc$vcov[vc$grp == "Residual"]
  c(R2_marginal = vf / (vf + vr + ve), R2_conditional = (vf + vr) / (vf + vr + ve))
}

# contrast weights on the EMM grid (diagnosis varies fastest, then repetition)
W_CHANGE <- list()                               # change within each group
for (st in names(STEPS)) for (g in seq_along(GROUPS)) {
  e <- rep(0, length(GROUPS)); e[g] <- 1
  W_CHANGE[[paste(GROUPS[g], st)]] <- kronecker(STEPS[[st]], e)
}
W_DIFF <- list()                                 # pairwise group contrasts of the changes
for (st in names(STEPS)) for (cn in names(CONTRASTS))
  W_DIFF[[paste0(cn, " | ", st)]] <- kronecker(STEPS[[st]], CONTRASTS[[cn]])

# ---- models -----------------------------------------------------------------
run_set <- function(set) {
  L <- load_data(set); d <- L$d
  emm <- it <- ch <- cc <- an <- co <- re <- fi <- models <- list()
  for (f in L$features) {
    m <- suppressMessages(lmer(as.formula(paste(f, "~ diagnosis * repetition + sex + (1 | patient)")),
                               data = d, REML = TRUE))
    models[[f]] <- m
    em <- emmeans(m, ~ diagnosis * repetition)
    a  <- as.data.frame(anova(m, type = 3, ddf = "Satterthwaite"))

    emm[[f]] <- add_feature(raw(em), f)
    it[[f]]  <- add_feature(cbind(term = "diagnosis:repetition", a["diagnosis:repetition", ]), f)
    ch[[f]]  <- add_feature(raw(contrast(em, W_CHANGE, adjust = "none")), f)
    cc[[f]]  <- add_feature(raw(contrast(em, W_DIFF, adjust = "none")), f)

    an[[f]] <- add_feature(cbind(term = rownames(a), a), f)
    sc <- as.data.frame(summary(m)$coefficients)
    ci <- suppressMessages(confint(m, parm = "beta_", method = "Wald"))
    co[[f]] <- add_feature(cbind(term = rownames(sc), sc, ci[rownames(sc), , drop = FALSE]), f)
    re[[f]] <- add_feature(as.data.frame(VarCorr(m)), f)
    r2 <- r2_nakagawa(m)
    fi[[f]] <- add_feature(data.frame(nobs = nobs(m), t(ngrps(m)), AIC = AIC(m), BIC = BIC(m),
                                      logLik = as.numeric(logLik(m)), REMLcrit = REMLcrit(m),
                                      isSingular = isSingular(m), R2_marginal = r2[["R2_marginal"]],
                                      R2_conditional = r2[["R2_conditional"]]), f)
  }
  it <- do.call(rbind, it); it$q_FDR <- p.adjust(it[["Pr(>F)"]], method = "BH")
  cc <- do.call(rbind, cc); cc$q_FDR <- bh_by(cc$p.value, cc$contrast)
  list(set = set, d = d, features = L$features, models = models,
       sheets = list(EMM = do.call(rbind, emm), interaction_test = it, changes = do.call(rbind, ch),
                     change_contrasts = cc, anova = do.call(rbind, an), coefficients = do.call(rbind, co),
                     random_effects = do.call(rbind, re), fit = do.call(rbind, fi)))
}

# ---- output -----------------------------------------------------------------
write_results <- function(R, out) {
  u <- unique(R$d[c("patient", "diagnosis")])
  info <- c(
    "Does the change across repeated productions of /a/ depend on the diagnosis?",
    "Model: value ~ diagnosis * repetition + sex + (1 | patient)   (lme4/lmerTest, REML)",
    "EMMs are averaged over sex with equal weights.",
    sprintf("Data: %d segments, %d patients (Benign %d, Dysplasia %d, Cancer %d).", nrow(R$d), nrow(u),
            sum(u$diagnosis == "Benign"), sum(u$diagnosis == "Dysplasia"), sum(u$diagnosis == "Cancer")),
    if (R$set == "standard") "Features: *_log = log10 of jitter/shimmer in %; shimmer_localdB and CPPS in dB."
    else "Features: band HNR in dB.",
    "",
    "EMM               estimated marginal means per group and production (95% CI).",
    "interaction_test  type III F test of diagnosis:repetition (Satterthwaite df).",
    "changes           change 1->2, 2->3, 1->3 within each group.",
    "change_contrasts  pairwise group contrasts of these changes (difference in change).",
    "anova, coefficients, random_effects, fit: full output of every model (one per feature).",
    "",
    "Values are not rounded. Factor coding: sum-to-zero (contr.sum).",
    sprintf("q_FDR = Benjamini-Hochberg within each family: one test (contrast x transition) across the %d features.",
            length(R$features)),
    "Green rows: q_FDR < 0.05.",
    "R2_marginal / R2_conditional: Nakagawa & Schielzeth (2013).")

  wb  <- createWorkbook()
  hdr <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "bottom")
  sig <- createStyle(fgFill = "#C6EFCE")
  addWorksheet(wb, "info")
  writeData(wb, "info", data.frame(info = info))
  setColWidths(wb, "info", 1, 120)
  for (nm in names(R$sheets)) {
    t <- R$sheets[[nm]]; rownames(t) <- NULL
    addWorksheet(wb, nm)
    writeData(wb, nm, t, headerStyle = hdr, withFilter = TRUE)
    if ("q_FDR" %in% names(t)) {
      hit <- which(t$q_FDR < ALPHA) + 1
      if (length(hit)) addStyle(wb, nm, sig, rows = hit, cols = seq_along(t), gridExpand = TRUE, stack = TRUE)
    }
    setColWidths(wb, nm, seq_along(t), "auto")
    freezePane(wb, nm, firstRow = TRUE)
  }
  saveWorkbook(wb, file.path(out, "lme_results.xlsx"), overwrite = TRUE)

  # residual diagnostics, one page per feature
  pdf(file.path(out, "diagnostics.pdf"), width = 10, height = 3.6)
  for (f in R$features) {
    m <- R$models[[f]]
    op <- par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
    plot(fitted(m), resid(m), pch = 16, cex = 0.6, xlab = "Fitted", ylab = "Residual",
         main = paste(f, "- residuals vs fitted")); abline(h = 0, lty = 2)
    qqnorm(resid(m), pch = 16, cex = 0.6, main = "Residuals Q-Q"); qqline(resid(m))
    rp <- ranef(m)$patient[, 1]
    qqnorm(rp, pch = 16, cex = 0.6, main = "Patient intercepts Q-Q"); qqline(rp)
    par(op)
  }
  invisible(dev.off())

  # compact figures for the supplement: one panel per feature
  label <- function(f) sub("^HNR_", "HNR ", gsub("_", " ", f))
  nc <- if (length(R$features) > 9) 6 else 4
  nr <- ceiling(length(R$features) / nc)
  panels <- list(
    residuals_qq     = function(m, f) { r <- resid(m) / sigma(m)
                         qqnorm(r, main = label(f), xlab = "", ylab = "", pch = 16, cex = 0.4)
                         qqline(r, col = "grey40") },
    residuals_fitted = function(m, f) { plot(fitted(m), resid(m) / sigma(m), main = label(f),
                         xlab = "", ylab = "", pch = 16, cex = 0.4); abline(h = 0, col = "grey40") },
    patient_qq       = function(m, f) { rp <- ranef(m)$patient[, 1]
                         qqnorm(rp, main = label(f), xlab = "", ylab = "", pch = 16, cex = 0.5)
                         qqline(rp, col = "grey40") })
  axes <- list(residuals_qq = c("Theoretical quantiles", "Standardized residuals"),
               residuals_fitted = c("Fitted values", "Standardized residuals"),
               patient_qq = c("Theoretical quantiles", "Patient random intercepts"))
  for (nm in names(panels)) {
    for (dev in c("pdf", "png")) {
      fn <- file.path(out, paste0("fig_", nm, ".", dev))
      if (dev == "pdf") pdf(fn, width = 2.2 * nc, height = 2.1 * nr)
      else png(fn, width = 2.2 * nc, height = 2.1 * nr, units = "in", res = 300)
      par(mfrow = c(nr, nc), mar = c(2.2, 2.2, 1.8, 0.6), oma = c(2, 2, 0, 0),
          mgp = c(1.2, 0.4, 0), tcl = -0.25, cex.main = 0.9, cex.axis = 0.75)
      for (f in R$features) panels[[nm]](R$models[[f]], f)
      mtext(axes[[nm]][1], side = 1, outer = TRUE, line = 0.6, cex = 0.8)
      mtext(axes[[nm]][2], side = 2, outer = TRUE, line = 0.6, cex = 0.8)
      invisible(dev.off())
    }
  }
}

for (set in FEATURE_SETS) {
  cat("\n=== Feature set:", set, "===\n")
  R <- run_set(set)
  out <- file.path(ROOT, "results", paste0("lme_", set))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_results(R, out)

  it <- R$sheets$interaction_test
  cat("Interaction diagnosis x repetition, q_FDR < 0.05:",
      if (any(it$q_FDR < ALPHA)) paste(it$feature[it$q_FDR < ALPHA], collapse = ", ") else "none", "\n")
  cc <- R$sheets$change_contrasts
  h  <- cc[cc$q_FDR < ALPHA, c("feature", "contrast", "estimate", "q_FDR")]
  cat("Differences in change between groups, q_FDR < 0.05:\n")
  if (nrow(h)) print(h, row.names = FALSE, digits = 3) else cat("none\n")
  cat("Singular fits:", sum(R$sheets$fit$isSingular), "of", length(R$features), "\n")
  cat("Saved:", file.path(out, "lme_results.xlsx"), "\n")
}
