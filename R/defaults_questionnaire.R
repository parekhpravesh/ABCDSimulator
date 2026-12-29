# ------------------------------------------------------------------------------
# defaults_questionnaire.R
#
# questionnaire_spec(): a generic block built from the counts in settings
# (n_continuous, n_binary, n_categorical, categorical_levels). It exercises the
# binary / categorical thresholding and gives a block that depends on several
# demographics at once. Variable names:
#
#     q_cont_01, ...   continuous, standardised scale (mean 0, SD 1 at reference)
#     q_bin_01,  ...   0/1 with prevalence settings$binary_prevalence
#     q_cat_01,  ...   integer levels 1..K with equal level probabilities
#
# Model (regression form), all outcomes share the same small effects:
#   latent = b_age * (age - 10) + b_sex * (sex - 1) + b_inc * (income - 3.5)
#            + b_edu * (education - 3) + residual
# Residual correlation among all outcomes = cor_within.
# ------------------------------------------------------------------------------

questionnaire_spec <- function(settings,
                               b_age = 0.05, b_sex = 0.20, b_inc = -0.08, b_edu = -0.05,
                               cor_within = 0.20) {
  n_c <- settings$n_continuous
  n_b <- settings$n_binary
  n_k <- settings$n_categorical
  q   <- n_c + n_b + n_k
  if (q == 0) return(NULL)

  vars <- c(sprintf("q_cont_%02d", seq_len(n_c)),
            sprintf("q_bin_%02d",  seq_len(n_b)),
            sprintf("q_cat_%02d",  seq_len(n_k)))
  var_type <- c(rep("continuous", n_c), rep("binary", n_b), rep("categorical", n_k))

  cond_vars <- c("ab_g_dyn__visit_age", "ab_g_stc__cohort_sex",
                 "ab_g_dyn__cohort_income__hhold__6lvl", "ab_g_dyn__cohort_edu__cgs")

  # Intercept chosen so the latent mean is 0 at age 10, male, income 3.5, education 3
  intercept <- -(b_age * 10 + b_sex * 1 + b_inc * 3.5 + b_edu * 3)
  coef <- matrix(c(intercept, b_age, b_sex, b_inc, b_edu), nrow = 5, ncol = q)

  resid_cov <- matrix(cor_within, q, q)
  diag(resid_cov) <- 1

  target_probs <- c(
    setNames(as.list(rep(settings$binary_prevalence, n_b)), vars[var_type == "binary"]),
    setNames(lapply(settings$categorical_levels, function(k) rep(1 / k, k)),
             vars[var_type == "categorical"])
  )

  block_spec(name = "questionnaire", vars = vars, cond_vars = cond_vars,
             coef = coef, resid_cov = resid_cov,
             var_type = var_type, target_probs = target_probs)
}
