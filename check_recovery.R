# ------------------------------------------------------------------------------
# check_recovery.R
#
# Sanity checks that the simulated data carry the planted structure. Base R
# only; the checks are deliberately simple (OLS and pairwise correlations),
# they are not a substitute for fitting the intended mixed model.
#
#   1. Fixed effects: OLS slope on age and sex per thickness ROI vs planted.
#   2. Residual correlation structure vs planted resid_cov.
#   3. Variance fractions: correlations of baseline residuals between
#      MZ twins, DZ twins, siblings, same-site unrelated, different-site pairs,
#      and within-subject correlation across visits, vs the values implied by
#      the settings.
#   4. Binary prevalence / categorical proportions in the questionnaire block.
#   5. Round trip: block_summary() on the simulated data -> block_spec(joint
#      form) must reproduce the planted regression coefficients.
#
# Run from the project folder:  Rscript check_recovery.R
# ------------------------------------------------------------------------------

source("R/simulate.R")
source_all("R")

settings <- sim_settings(seed = 20260101)
blocks   <- list(desikan_thickness_spec(), questionnaire_spec(settings))
# For the parameter-recovery checks, run without the scanner effect and the
# QC-driven missingness (imaging_blocks = none); they are checked in section 7.
sim      <- sim_abcd(settings, blocks, imaging_blocks = character(0))
data     <- merge_tables(sim$demographics, sim$tables)   # wide table for the checks
thk      <- blocks[[1]]
qst      <- blocks[[2]]

ok <- function(test, msg) cat(sprintf("[%s] %s\n", if (test) " OK " else "FAIL", msg))

# ---- 0. tables are keyed and reproducible from a saved demographics file -----
cat("\n0. Table layout\n")
ok(identical(names(sim$tables), c("desikan_thickness", "questionnaire")), "one table per block")
ok(all(sapply(sim$tables, function(t) identical(names(t)[1:2], c("participant_id", "session_id")))),
   "every outcome table starts with participant_id, session_id")
ok(nrow(data) == nrow(sim$demographics), "merge keeps one row per visit")

tmp <- tempfile(fileext = ".parquet")
write_sim_parquet(sim$demographics, tmp)                    # labelled factors
demo_back <- nanoparquet::read_parquet(tmp)
thk_again <- sim_block(demo_back, thk, settings, seed = sim$truth$block_seeds[1])
ok(isTRUE(all.equal(as.data.frame(thk_again), as.data.frame(sim$tables$desikan_thickness))),
   "block regenerated from the saved (labelled) demographics file is identical")

# ---- 1. fixed effects --------------------------------------------------------
cat("\n1. Fixed effects (OLS, all visits pooled)\n")
X <- cbind(1, data$ab_g_dyn__visit_age, data$ab_g_stc__cohort_sex)
Y <- as.matrix(data[, thk$vars])
B_hat <- solve(crossprod(X), crossprod(X, Y))
resid <- Y - X %*% B_hat

age_err <- B_hat[2, ] - thk$coef["ab_g_dyn__visit_age", ]
sex_err <- B_hat[3, ] - thk$coef["ab_g_stc__cohort_sex", ]
cat(sprintf("   age slope: planted mean %.4f, recovered mean %.4f, max |error| %.4f\n",
            mean(thk$coef[2, ]), mean(B_hat[2, ]), max(abs(age_err))))
cat(sprintf("   sex effect: planted %.4f, recovered mean %.4f (SD across ROIs %.4f)\n",
            thk$coef[3, 1], mean(B_hat[3, ]), sd(B_hat[3, ])))
ok(max(abs(age_err)) < 0.005, "age slopes recovered within 0.005 mm/yr")
ok(abs(mean(B_hat[3, ]) - thk$coef[3, 1]) < 0.005, "mean sex effect recovered within 0.005 mm")

# ---- 2. residual covariance --------------------------------------------------
cat("\n2. Residual covariance\n")
S_hat <- cov(resid)
R_hat <- cov2cor(S_hat); R_true <- cov2cor(thk$resid_cov)
off   <- upper.tri(R_hat)
cat(sprintf("   SD ratio (recovered / planted): mean %.3f, range %.3f-%.3f\n",
            mean(sqrt(diag(S_hat)) / sqrt(diag(thk$resid_cov))),
            min(sqrt(diag(S_hat)) / sqrt(diag(thk$resid_cov))),
            max(sqrt(diag(S_hat)) / sqrt(diag(thk$resid_cov)))))
cat(sprintf("   off-diagonal correlations: cor(recovered, planted) = %.3f, max |diff| = %.3f\n",
            cor(R_hat[off], R_true[off]), max(abs(R_hat[off] - R_true[off]))))
ok(max(abs(R_hat[off] - R_true[off])) < 0.05, "residual correlations recovered within 0.05")

# ---- 3. variance fractions ---------------------------------------------------
cat("\n3. Variance fractions (baseline residuals, correlations averaged over all ROIs)\n")
base <- data$visit_number == 1
rb   <- resid[base, ]            # n_baseline x n_roi residual matrix
bd   <- data[base, ]

# mean over ROIs of the correlation between residuals of paired rows i and j
mean_pair_cor <- function(i, j) mean(sapply(seq_len(ncol(rb)), function(k) cor(rb[i, k], rb[j, k])))

pair_cor <- function(group, keep) {
  # correlation between the two members of each 2-member group
  g <- split(seq_len(nrow(rb))[keep], group[keep])
  g <- g[lengths(g) == 2]
  i <- sapply(g, `[`, 1); j <- sapply(g, `[`, 2)
  c(cor = mean_pair_cor(i, j), n_pairs = length(g))
}
mz  <- pair_cor(bd$ab_g_stc__design_id__birth, !is.na(bd$zygosity) & bd$zygosity == 1)
dz  <- pair_cor(bd$ab_g_stc__design_id__birth, !is.na(bd$zygosity) & bd$zygosity == 2)
sib <- pair_cor(bd$ab_g_stc__design_id__fam,   bd$ab_g_stc__design_famrel == 1)

# same site, different family: random pairs
set.seed(1)
idx1 <- sample(which(bd$ab_g_stc__design_famrel == 0), 5000)
same_site <- sapply(idx1, function(i) {
  cand <- which(bd$ab_g_dyn__design_site == bd$ab_g_dyn__design_site[i] &
                bd$ab_g_stc__design_id__fam != bd$ab_g_stc__design_id__fam[i])
  sample(cand, 1)
})
diff_site <- sapply(idx1, function(i) {
  cand <- which(bd$ab_g_dyn__design_site != bd$ab_g_dyn__design_site[i])
  sample(cand, 1)
})
# within subject across visits 1 and 2 (rows of visit 2 matched to baseline rows)
v2   <- which(data$visit_number == 2)
m12  <- match(data$participant_id[v2], bd$participant_id)
ws   <- mean(sapply(seq_len(ncol(resid)), function(k) cor(rb[m12, k], resid[v2, k])))

expected <- c(
  MZ_twins       = settings$var_site + settings$var_family + settings$var_twin_mz,
  DZ_twins       = settings$var_site + settings$var_family + settings$var_twin_dz,
  siblings       = settings$var_site + settings$var_family,
  same_site      = settings$var_site,
  different_site = 0,
  within_subject = settings$var_site + settings$var_family + settings$var_subject
)
observed <- c(mz["cor"], dz["cor"], sib["cor"],
              mean_pair_cor(idx1, same_site), mean_pair_cor(idx1, diff_site), ws)
tab <- data.frame(expected = round(expected, 3), observed = round(observed, 3),
                  n = c(mz["n_pairs"], dz["n_pairs"], sib["n_pairs"], 5000, 5000, length(v2)))
print(tab)
ok(max(abs(expected - observed)) < 0.05, "all pairwise correlations within 0.05 of expected")

# ---- 4. questionnaire block --------------------------------------------------
cat("\n4. Questionnaire block\n")
bin_vars <- qst$vars[qst$var_type == "binary"]
cat_vars <- qst$vars[qst$var_type == "categorical"]
prev <- colMeans(data[, bin_vars, drop = FALSE])
cat("   binary prevalence:", round(prev, 3), "(target", settings$binary_prevalence, ")\n")
for (v in cat_vars) cat("   ", v, "proportions:", round(prop.table(table(data[[v]])), 3), "\n")
ok(all(abs(prev - settings$binary_prevalence) < 0.01), "binary prevalences match target")
# dependency on sex survives thresholding: females should have higher prevalence (b_sex > 0)
by_sex <- tapply(data[[bin_vars[1]]], data$ab_g_stc__cohort_sex, mean)
cat(sprintf("   %s prevalence by sex: male %.3f, female %.3f\n", bin_vars[1], by_sex[1], by_sex[2]))
ok(by_sex[2] > by_sex[1], "binary outcome depends on sex in the planted direction")

# ---- 5. joint-form round trip ----------------------------------------------
cat("\n5. Joint-form round trip (block_summary -> block_spec)\n")
# The conditional-MVN conversion is mathematically identical to OLS, so the
# coefficients must match B_hat from step 1 to numerical precision, and the
# residual covariance must match the OLS residual covariance.
s   <- block_summary(data, thk$vars, thk$cond_vars)
rt  <- block_spec("roundtrip", thk$vars, thk$cond_vars, mean = s$mean, cov = s$cov)
cat(sprintf("   max |coef difference| vs OLS: %.2e;  max |resid_cov difference| vs OLS: %.2e\n",
            max(abs(rt$coef - B_hat)), max(abs(rt$resid_cov - S_hat))))
ok(max(abs(rt$coef - B_hat)) < 1e-8, "joint form reproduces OLS coefficients")
ok(max(abs(rt$resid_cov - S_hat)) < 1e-6, "joint form reproduces OLS residual covariance")
cat("\n")

# ---- 6. random block generator ----------------------------------------------
cat("\n6. random_block_spec()\n")
tpl <- desikan_template()
exact <- desikan_thickness_spec(seed = 1, jitter = 0)
ok(isTRUE(all.equal(unname(exact$coef["ab_g_dyn__visit_age", ]), tpl$ab_g_dyn__visit_age)) &&
   isTRUE(all.equal(unname(sqrt(diag(exact$resid_cov))), tpl$sd)) &&
   isTRUE(all.equal(unname(exact$coef[1, ] + 10 * exact$coef[2, ] + exact$coef[3, ]), tpl$mean)),
   "jitter = 0 reproduces the hand-set table exactly")
j1 <- desikan_thickness_spec(seed = 1, jitter = 0.05)
j2 <- desikan_thickness_spec(seed = 2, jitter = 0.05)
ratio <- j1$generator$means / tpl$mean
cat(sprintf("   jitter 0.05: mean multiplier range %.3f-%.3f; cor levels %s\n",
            min(ratio), max(ratio), paste(round(j1$generator$cor_levels, 3), collapse = "/")))
ok(all(abs(log(ratio)) < 0.2) && !identical(j1$coef, j2$coef), "jittered specs differ by seed and stay near the template")
ok(identical(desikan_thickness_spec(seed = 3)$coef, desikan_thickness_spec(seed = 3)$coef), "same seed -> same spec")

min_eig <- function(S) min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
free <- list(
  factor  = random_block_spec("f", c("ab_g_dyn__visit_age"), seed = 11, n_vars = 40, cor_method = "factor"),
  wishart = random_block_spec("w", c("ab_g_dyn__visit_age"), seed = 12, n_vars = 40, cor_method = "wishart"),
  block   = random_block_spec("b", c("ab_g_dyn__visit_age"), seed = 13, n_vars = 40, cor_method = "block"),
  ar1     = random_block_spec("a", c("ab_g_dyn__visit_age"), seed = 14, n_vars = 40, cor_method = "ar1")
)
for (nm in names(free)) {
  Rf <- cov2cor(free[[nm]]$resid_cov); o <- upper.tri(Rf)
  cat(sprintf("   %-7s min eigenvalue %.4f, off-diagonal cor mean %.3f, range %.2f..%.2f\n",
              nm, min_eig(free[[nm]]$resid_cov), mean(Rf[o]), min(Rf[o]), max(Rf[o])))
}
ok(all(sapply(free, function(s) min_eig(s$resid_cov)) > 0), "all random correlation methods give positive-definite residual covariance")

# free-mode block with mixed types through the full pipeline
mixed <- random_block_spec("mixed", c("ab_g_dyn__visit_age", "ab_g_stc__cohort_sex"), seed = 21,
                           n_vars = 6, var_type = c("continuous", "continuous", "binary", "binary",
                                                    "categorical", "categorical"))
tb <- sim_block(sim$demographics, mixed, settings, seed = 99)
cat(sprintf("   mixed block: binary prevalences %s (targets %s); categorical levels %s\n",
            paste(round(colMeans(tb[, 5:6]), 3), collapse = "/"),
            paste(round(unlist(mixed$target_probs[c("mixed_003", "mixed_004")]), 3), collapse = "/"),
            paste(sapply(tb[, 7:8], max), collapse = "/")))
ok(all(abs(colMeans(tb[, 5:6]) - unlist(mixed$target_probs[c("mixed_003", "mixed_004")])) < 0.01),
   "free-mode binary variables hit their sampled prevalences")
cat("\n")

# ---- 7. structure features: dropout, scanners, dates, QC missingness -------
cat("\n7. Dropout, scanners, dates, QC missingness\n")
demo <- sim$demographics
base <- demo[demo$visit_number == 1, ]
last <- tapply(demo$visit_number, demo$participant_id, max)[base$participant_id]
ret_income <- tapply(last == max(demo$visit_number), base$ab_g_dyn__cohort_income__hhold__6lvl, mean)
cat("   P(reached last visit) by income level:", round(ret_income, 3), "\n")
ok(all(diff(ret_income) > -0.02) && ret_income[6] > ret_income[1] + 0.05,
   "retention increases with household income")
ok(all(abs(table(demo$visit_number) / nrow(base) - settings$visit_retention) < 0.03),
   "marginal retention within 0.03 of settings")

ok(all(tapply(demo$ab_g_dyn__design_mr__manufact, demo$ab_g_dyn__design_site, function(x) length(unique(x))) == 1),
   "one manufacturer per site")
ok(all(sub("scanner-(..)-.*", "\\1", demo$ab_g_dyn__design_mr__serial) == sprintf("%02d", demo$ab_g_dyn__design_site)),
   "scanner IDs are nested within sites")

age_from_dates <- as.numeric(demo$ab_g_dyn__visit_dtt - demo$ab_g_stc__cohort_dob) / 365.25
ok(max(abs(age_from_dates - demo$ab_g_dyn__visit_age)) < 2 / 365.25, "visit date - DOB equals visit age")
tw <- base[base$ab_g_stc__design_famrel == 2, ]
ok(all(tapply(as.numeric(tw$ab_g_stc__cohort_dob), tw$ab_g_stc__design_id__birth, function(x) length(unique(x))) == 1),
   "twins share a date of birth")

# scanner component: residual correlation between two visits of different
# subjects on the same scanner vs the same site but different scanner
thk_sc <- sim_block(demo, thk, settings, seed = 5, scanner_effect = TRUE)
Xs <- cbind(1, demo$ab_g_dyn__visit_age, demo$ab_g_stc__cohort_sex)
Rs <- as.matrix(thk_sc[, thk$vars]) - Xs %*% solve(crossprod(Xs), crossprod(Xs, as.matrix(thk_sc[, thk$vars])))
two_scanner_sites <- names(which(tapply(demo$ab_g_dyn__design_mr__serial, demo$ab_g_dyn__design_site,
                                        function(x) length(unique(x))) == 2))
if (length(two_scanner_sites)) {
  set.seed(2)
  rows <- which(demo$ab_g_dyn__design_site %in% two_scanner_sites & demo$ab_g_stc__design_famrel == 0)
  i <- sample(rows, min(4000, length(rows)))
  same_sc <- sapply(i, function(r) sample(which(demo$ab_g_dyn__design_mr__serial == demo$ab_g_dyn__design_mr__serial[r] &
                                                demo$participant_id != demo$participant_id[r]), 1))
  diff_sc <- sapply(i, function(r) sample(which(demo$ab_g_dyn__design_site == demo$ab_g_dyn__design_site[r] &
                                                demo$ab_g_dyn__design_mr__serial != demo$ab_g_dyn__design_mr__serial[r]), 1))
  c_same <- mean(sapply(seq_len(ncol(Rs)), function(k) cor(Rs[i, k], Rs[same_sc, k])))
  c_diff <- mean(sapply(seq_len(ncol(Rs)), function(k) cor(Rs[i, k], Rs[diff_sc, k])))
  # With only a few two-scanner sites the realised site variance is noisy, so
  # test the within-site contrast: same scanner minus other scanner = var_scanner
  cat(sprintf("   residual correlation same scanner %.3f, same site/other scanner %.3f: difference %.3f (expected %.3f)\n",
              c_same, c_diff, c_same - c_diff, settings$var_scanner))
  ok(abs((c_same - c_diff) - settings$var_scanner) < 0.02, "scanner variance component recovered")
}

qc <- sim_qc_flags(demo, settings, seed = 3)
fail_by_visit <- tapply(qc$mr_y_qc__incl__smri__t1_indicator == 0, qc$session_id, mean)
cat("   T1 QC failure by visit:", round(fail_by_visit, 3), "\n")
ok(all(diff(fail_by_visit) < 0), "QC failure decreases with age")
tb <- apply_missingness(thk_sc, qc = qc, mcar = 0.01, seed = 4)
na_qc <- is.na(tb[[3]])[qc$mr_y_qc__incl__smri__t1_indicator == 0]
cat(sprintf("   missing after QC + 1%% MCAR: %.3f of values; QC-failed visits all NA: %s\n",
            mean(is.na(as.matrix(tb[, thk$vars]))), all(na_qc)))
ok(all(na_qc) && abs(mean(is.na(as.matrix(tb[, thk$vars]))) - (mean(fail_by_visit) * 1 + 0.01)) < 0.02,
   "QC-driven and MCAR missingness applied")
cat("\n")
