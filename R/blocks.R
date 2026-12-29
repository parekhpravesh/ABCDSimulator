# ------------------------------------------------------------------------------
# blocks.R
#
# An "outcome block" is a set of variables (e.g. 68 cortical thickness ROIs)
# that are simulated jointly, conditional on demographic columns that already
# exist in the data (age, sex, income, ...).
#
#   block_spec()    describe a block: which variables, which conditioning
#                   variables, and the multivariate model. Two input forms:
#
#     (a) joint form:      mean + cov over c(cond_vars, vars), i.e. exactly
#                          what you get from colMeans() and cov() on real data.
#     (b) regression form: coef (intercept + one row per cond_var, one column
#                          per outcome) + resid_cov (outcome x outcome).
#
#                   Form (a) is converted to (b) with the usual conditional
#                   multivariate-normal formulas.
#
#   block_summary() helper to compute the joint form from a data.frame.
#
#   sim_block()     simulate the block for every row of `data`:
#
#       Y = intercept + D %*% coef + residual
#
#                   where the residual has the correlation structure resid_cov
#                   and is split into site + (scanner) + family + twin + subject
#                   + visit components according to the variance fractions in
#                   settings.
#                   Binary / categorical outcomes are obtained by thresholding
#                   the simulated (latent) values at empirical quantiles.
# ------------------------------------------------------------------------------

# ---- block_spec --------------------------------------------------------------
# name          label for the block (used in messages and in the truth object)
# vars          character: outcome variable names
# cond_vars     character or NULL: names of numeric columns in the data that the
#               block is conditioned on. NULL means no dependency.
# mean, cov     joint form (named vector / matrix over c(cond_vars, vars))
# coef          regression form: matrix (1 + length(cond_vars)) x length(vars),
#               first row = intercept, remaining rows in the order of cond_vars
# resid_cov     regression form: length(vars) x length(vars) residual covariance
# var_type      character of length(vars): "continuous" (default), "binary" or
#               "categorical"
# target_probs  named list: for a binary var the target prevalence (scalar),
#               for a categorical var the vector of level probabilities
block_spec <- function(name, vars, cond_vars = NULL,
                       mean = NULL, cov = NULL,
                       coef = NULL, resid_cov = NULL,
                       var_type = rep("continuous", length(vars)),
                       target_probs = list()) {
  q <- length(vars)
  p <- length(cond_vars)
  stopifnot(q >= 1, length(var_type) == q,
            all(var_type %in% c("continuous", "binary", "categorical")))

  if (!is.null(mean) && !is.null(cov)) {
    # ---- joint form -> regression form ----------------------------------
    all_vars <- c(cond_vars, vars)
    stopifnot(!is.null(names(mean)), !is.null(dimnames(cov)),
              all(all_vars %in% names(mean)),
              all(all_vars %in% rownames(cov)), all(all_vars %in% colnames(cov)))
    mean <- mean[all_vars]
    cov  <- cov[all_vars, all_vars, drop = FALSE]

    if (p > 0) {
      S_dd <- cov[cond_vars, cond_vars, drop = FALSE]
      S_dy <- cov[cond_vars, vars,      drop = FALSE]
      S_yy <- cov[vars,      vars,      drop = FALSE]
      B    <- solve(S_dd, S_dy)                              # p x q slopes
      b0   <- mean[vars] - as.vector(mean[cond_vars] %*% B)  # intercepts
      coef      <- rbind(b0, B)
      resid_cov <- S_yy - t(S_dy) %*% B
    } else {
      coef      <- matrix(mean[vars], nrow = 1)
      resid_cov <- cov[vars, vars, drop = FALSE]
    }
    source <- "joint"
  } else if (!is.null(coef) && !is.null(resid_cov)) {
    # ---- regression form supplied directly ------------------------------
    coef <- as.matrix(coef)
    stopifnot(nrow(coef) == p + 1, ncol(coef) == q,
              nrow(resid_cov) == q, ncol(resid_cov) == q)
    source <- "regression"
  } else {
    stop("block_spec(): supply either (mean, cov) or (coef, resid_cov)")
  }

  dimnames(coef)      <- list(c("(Intercept)", cond_vars), vars)
  dimnames(resid_cov) <- list(vars, vars)
  resid_cov <- (resid_cov + t(resid_cov)) / 2            # enforce symmetry

  if (any(eigen(resid_cov, symmetric = TRUE, only.values = TRUE)$values < -1e-8)) {
    stop("block_spec(): residual covariance of block '", name, "' is not positive semi-definite")
  }

  # thresholds need target probabilities
  for (i in which(var_type != "continuous")) {
    tp <- target_probs[[vars[i]]]
    if (is.null(tp)) stop("block_spec(): target_probs missing for '", vars[i], "'")
    if (var_type[i] == "binary" && (length(tp) != 1 || tp <= 0 || tp >= 1))
      stop("block_spec(): binary target_probs for '", vars[i], "' must be a single prevalence in (0, 1)")
    if (var_type[i] == "categorical" && (length(tp) < 2 || abs(sum(tp) - 1) > 1e-8))
      stop("block_spec(): categorical target_probs for '", vars[i], "' must be level probabilities summing to 1")
  }

  structure(list(name = name, vars = vars, cond_vars = cond_vars,
                 coef = coef, resid_cov = resid_cov,
                 var_type = var_type, target_probs = target_probs,
                 source = source),
            class = c("block_spec", "list"))
}

print.block_spec <- function(x, ...) {
  cat(sprintf("Block '%s': %d outcome(s), conditioned on %s [%s form]\n",
              x$name, length(x$vars),
              if (length(x$cond_vars)) paste(x$cond_vars, collapse = ", ") else "nothing",
              x$source))
  invisible(x)
}

# ---- block_summary -----------------------------------------------------------
# Compute the joint mean and covariance of c(cond_vars, vars) from a data.frame
# (e.g. real ABCD data). Rows with any NA in these columns are dropped.
# The result can be passed straight to block_spec(mean = , cov = ).
block_summary <- function(data, vars, cond_vars = NULL) {
  cols <- c(cond_vars, vars)
  x    <- data[, cols, drop = FALSE]
  x    <- x[complete.cases(x), , drop = FALSE]
  x    <- as.matrix(x)
  list(mean = colMeans(x), cov = cov(x), n = nrow(x))
}

# ---- sim_block ---------------------------------------------------------------
# data      the demographics table (from sim_demographics_table(), or read back
#           from a saved parquet file; labelled factor columns are converted
#           back to their integer codes automatically). If the block conditions
#           on variables from another outcome table, merge that table onto the
#           demographics first (see merge_tables()).
# spec      a block_spec
# settings  from sim_settings(); supplies the variance fractions
# seed      optional seed for this block (set it to make the table reproducible
#           independently of other blocks)
# scanner_effect  TRUE for imaging-type blocks: adds a scanner-level component
#           (grouped by ab_g_dyn__design_mr__serial) with fraction
#           settings$var_scanner. FALSE (default): that fraction goes to the
#           visit-level noise instead, so the total variance is the same.
# id_cols   identifier columns copied into the output
# Returns a data.frame: id_cols + one column per outcome in spec$vars, one row
# per row of `data`.
sim_block <- function(data, spec, settings, seed = NULL, scanner_effect = FALSE,
                      id_cols = c("participant_id", "session_id")) {
  if (!is.null(seed)) set.seed(seed)
  data <- unlabel_levels(data)        # factors (from a labelled file) -> integer codes
  missing_ids <- setdiff(id_cols, names(data))
  if (length(missing_ids)) stop("sim_block(): id columns not in data: ", paste(missing_ids, collapse = ", "))
  q <- length(spec$vars)
  n <- nrow(data)

  # ---- conditional mean --------------------------------------------------
  if (length(spec$cond_vars)) {
    missing <- setdiff(spec$cond_vars, names(data))
    if (length(missing)) stop("sim_block(): conditioning columns not in data: ",
                              paste(missing, collapse = ", "))
    D <- as.matrix(data[, spec$cond_vars, drop = FALSE])
    if (!is.numeric(D) || anyNA(D)) stop("sim_block(): conditioning columns must be numeric without NA")
    M <- cbind(1, D) %*% spec$coef
  } else {
    M <- matrix(spec$coef[1, ], nrow = n, ncol = q, byrow = TRUE)
  }

  # ---- residual: sum of components with covariance resid_cov -------------
  # draw_level(): one MVN draw per level of `group`, expanded to all rows
  draw_level <- function(group) {
    idx <- as.integer(factor(group))
    Z   <- MASS::mvrnorm(n = max(idx), mu = rep(0, q), Sigma = spec$resid_cov)
    if (q == 1) Z <- matrix(Z, ncol = 1)
    Z[idx, , drop = FALSE]
  }

  f_site    <- settings$var_site
  f_scanner <- if (scanner_effect) settings$var_scanner else 0
  f_family  <- settings$var_family
  f_visit   <- 1 - f_site - f_scanner - f_family - settings$var_subject

  # subject fraction: var_subject, minus the twin share for twins
  is_twin  <- data$ab_g_stc__design_famrel == 2
  f_twin   <- ifelse(is_twin,
                     ifelse(data$zygosity == 1, settings$var_twin_mz, settings$var_twin_dz),
                     0)
  f_subj   <- settings$var_subject - f_twin

  E <- sqrt(f_site)   * draw_level(data$ab_g_dyn__design_site) +
       sqrt(f_family) * draw_level(data$ab_g_stc__design_id__fam) +
       (if (scanner_effect) sqrt(f_scanner) * draw_level(data$ab_g_dyn__design_mr__serial) else 0) +
       sqrt(f_subj)   * draw_level(data$participant_id) +
       sqrt(f_twin)   * draw_level(data$ab_g_stc__design_id__birth) +
       sqrt(f_visit)  * draw_level(seq_len(n))

  Y <- M + E
  colnames(Y) <- spec$vars
  Y <- as.data.frame(Y)

  # ---- thresholding for binary / categorical outcomes --------------------
  for (i in seq_len(q)) {
    v  <- spec$vars[i]
    tp <- spec$target_probs[[v]]
    if (spec$var_type[i] == "binary") {
      Y[[v]] <- as.integer(Y[[v]] > quantile(Y[[v]], 1 - tp))
    } else if (spec$var_type[i] == "categorical") {
      cuts   <- quantile(Y[[v]], cumsum(tp)[-length(tp)])
      Y[[v]] <- as.integer(cut(Y[[v]], breaks = c(-Inf, cuts, Inf), labels = FALSE))
    }
  }
  cbind(data[, id_cols, drop = FALSE], Y)
}
