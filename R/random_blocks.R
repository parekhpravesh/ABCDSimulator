# ------------------------------------------------------------------------------
# random_blocks.R
#
# random_block_spec(): build a block_spec whose parameters are *sampled* from
# distributions under a seed, so that many different but comparable blocks can
# be generated (e.g. for repeated simulation studies).
#
# Two modes, chosen by the `template` argument:
#
#   TEMPLATE MODE (template = a data.frame)
#     Each variable's mean, SD and slopes are the template values multiplied
#     by a log-normal jitter exp(N(0, jitter)), so jitter = 0.05 means ~5 %
#     perturbation and jitter = 0 reproduces the template exactly. Domain
#     knowledge (which regions are thick, which thin fast, which are
#     correlated) is kept; only the numbers wobble.
#     Template columns:
#        var      variable name
#        mean     mean of the variable at the reference values of cond_vars
#        sd       residual SD
#        <cond>   one column per conditioning variable with its slope
#                 (missing column = slope 0)
#        group    optional: variables in the same group share cor_levels["group"]
#        pair     optional: variables in the same pair share cor_levels["pair"]
#                 (e.g. left/right homologues)
#     Residual correlation = "block" method built from group/pair, with the
#     three levels in cor_levels also jittered (additively, N(0, jitter)).
#
#   FREE MODE (template = NULL)
#     n_vars variables with means, SDs and slopes drawn from the *_dist
#     functions (FEMA-style defaults: slopes ~ U(-0.2, 0.2)) and a residual
#     correlation from cor_method:
#        "factor"   k latent factors: cov2cor(L L' + I), L ~ N(0, loading_sd)
#        "wishart"  cov2cor(rWishart(df, I)); larger df -> weaker correlations
#        "block"    random group membership; within-group vs between-group levels
#        "ar1"      rho^|i-j| for ordered variables
#
# Binary / categorical variables: give var_type (free mode) or a `type` column
# in the template; their target probabilities are drawn from prevalence_dist /
# levels_dist unless supplied in target_probs.
#
# Everything that was sampled is stored in spec$generator so the truth object
# is complete.
# ------------------------------------------------------------------------------

random_block_spec <- function(name,
                              cond_vars  = NULL,
                              seed       = 1,
                              ref_values = NULL,     # named: reference value of each cond_var at which `mean` holds
                              # ---- template mode ----
                              template   = NULL,
                              jitter     = 0.05,
                              cor_levels = c(base = 0.30, group = 0.45, pair = 0.65),
                              # ---- free mode ----
                              n_vars     = NULL,
                              var_names  = NULL,
                              mean_dist  = function(q) runif(q, 0, 1),
                              sd_dist    = function(q) runif(q, 0.5, 1.5),
                              slope_dist = function(p, q) matrix(runif(p * q, -0.2, 0.2), p, q),
                              cor_method = c("factor", "wishart", "block", "ar1"),
                              cor_args   = list(),
                              var_type   = NULL,
                              target_probs    = list(),
                              prevalence_dist = function(n) runif(n, 0.1, 0.5),
                              levels_dist     = function(n) sample(2:6, n, replace = TRUE)) {
  set.seed(seed)
  p <- length(cond_vars)
  if (is.null(ref_values)) ref_values <- setNames(rep(0, p), cond_vars)
  stopifnot(length(ref_values) == p, all(cond_vars %in% names(ref_values)))
  cor_method <- match.arg(cor_method)

  if (!is.null(template)) {
    # ---- template mode ---------------------------------------------------
    stopifnot(all(c("var", "mean", "sd") %in% names(template)))
    q     <- nrow(template)
    vars  <- as.character(template$var)
    lnj   <- function(n) exp(rnorm(n, 0, jitter))
    means <- template$mean * lnj(q)
    sds   <- template$sd   * lnj(q)
    slopes <- matrix(0, p, q, dimnames = list(cond_vars, vars))
    for (cv in cond_vars) {
      if (cv %in% names(template)) slopes[cv, ] <- template[[cv]] * lnj(q)
    }
    cl <- cor_levels + rnorm(length(cor_levels), 0, jitter)
    cl <- pmin(pmax(cl, 0), 0.95)
    group <- if ("group" %in% names(template)) template$group else seq_len(q)
    pair  <- if ("pair"  %in% names(template)) template$pair  else seq_len(q)
    R <- make_block_cor(group, pair, cl["base"], cl["group"], cl["pair"])
    if (is.null(var_type)) {
      var_type <- if ("type" %in% names(template)) as.character(template$type) else rep("continuous", q)
    }
    sampled <- list(mode = "template", means = means, sds = sds, slopes = slopes, cor_levels = cl)
  } else {
    # ---- free mode -------------------------------------------------------
    stopifnot(!is.null(n_vars), n_vars >= 1)
    q      <- n_vars
    vars   <- if (is.null(var_names)) sprintf("%s_%03d", name, seq_len(q)) else var_names
    stopifnot(length(vars) == q)
    means  <- mean_dist(q)
    sds    <- sd_dist(q)
    slopes <- slope_dist(p, q)
    if (p == 0) slopes <- matrix(0, 0, q)
    slopes <- matrix(slopes, p, q, dimnames = list(cond_vars, vars))
    R <- switch(cor_method,
      factor  = make_factor_cor(q, cor_args),
      wishart = make_wishart_cor(q, cor_args),
      block   = { g <- sample(cor_args$n_groups %||% max(1, round(q / 5)), q, replace = TRUE)
                  make_block_cor(g, seq_len(q), cor_args$base %||% 0.1, cor_args$group %||% 0.5, 0) },
      ar1     = make_ar1_cor(q, cor_args$rho %||% 0.7))
    if (is.null(var_type)) var_type <- rep("continuous", q)
    sampled <- list(mode = "free", means = means, sds = sds, slopes = slopes, cor_method = cor_method)
  }

  # ---- target probabilities for non-continuous variables -----------------
  stopifnot(length(var_type) == q)
  for (i in which(var_type != "continuous")) {
    if (is.null(target_probs[[vars[i]]])) {
      target_probs[[vars[i]]] <- if (var_type[i] == "binary") {
        prevalence_dist(1)
      } else {
        k <- levels_dist(1); pr <- runif(k, 0.5, 1.5); pr / sum(pr)
      }
    }
  }

  # ---- assemble regression form ------------------------------------------
  # intercept so that the mean equals `means` at the reference cond_var values
  intercept <- means - as.vector(ref_values[cond_vars] %*% slopes)
  coef      <- rbind(intercept, slopes)
  resid_cov <- outer(sds, sds) * R

  spec <- block_spec(name, vars, cond_vars, coef = coef, resid_cov = resid_cov,
                     var_type = var_type, target_probs = target_probs)
  spec$generator <- c(list(seed = seed, jitter = jitter, ref_values = ref_values), sampled)
  spec
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- correlation matrix builders (all return a valid correlation matrix) ----

make_block_cor <- function(group, pair, base, within_group, within_pair) {
  q <- length(group)
  R <- matrix(base, q, q)
  R[outer(group, group, "==")] <- within_group
  R[outer(pair,  pair,  "==")] <- within_pair
  diag(R) <- 1
  ensure_cor_pd(R)
}

make_factor_cor <- function(q, args) {
  k          <- args$n_factors  %||% max(1, round(q / 10))
  loading_sd <- args$loading_sd %||% 0.8
  L <- matrix(rnorm(q * k, 0, loading_sd), q, k)
  cov2cor(L %*% t(L) + diag(q))
}

make_wishart_cor <- function(q, args) {
  df <- args$df %||% (q + 2)            # small df -> strong random correlations
  cov2cor(stats::rWishart(1, df, diag(q))[, , 1])
}

make_ar1_cor <- function(q, rho) {
  rho ^ abs(outer(seq_len(q), seq_len(q), "-"))
}

# Clip negative eigenvalues and rescale to unit diagonal
ensure_cor_pd <- function(R, eps = 1e-6) {
  e <- eigen(R, symmetric = TRUE)
  if (min(e$values) > eps) return(R)
  R <- e$vectors %*% diag(pmax(e$values, eps)) %*% t(e$vectors)
  cov2cor(R)
}

# ---- template helper for the Desikan thickness block ------------------------
# Expands desikan_rois (34 ROIs) to 68 lh/rh variables with the ABCD 7.0 names.
desikan_template <- function(sex_effect = -0.01) {
  r <- desikan_rois
  data.frame(
    var   = c(sprintf("mr_y_smri__thk__dsk__%s__lh_mean", r$roi),
              sprintf("mr_y_smri__thk__dsk__%s__rh_mean", r$roi)),
    mean  = rep(r$mean, 2),
    sd    = rep(r$sd, 2),
    ab_g_dyn__visit_age  = rep(r$age_slope, 2),
    ab_g_stc__cohort_sex = rep(sex_effect, 2 * nrow(r)),
    group = rep(r$lobe, 2),
    pair  = rep(r$roi, 2),
    stringsAsFactors = FALSE
  )
}
