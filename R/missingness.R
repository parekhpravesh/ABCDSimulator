# ------------------------------------------------------------------------------
# missingness.R
#
# Item-level missingness within observed visits. Two mechanisms:
#
#   sim_qc_flags(demo, settings, seed)
#       One row per visit with an imaging QC inclusion flag,
#       mr_y_qc__incl__smri__t1_indicator (1 = recommended for inclusion,
#       0 = failed QC). The probability of failing depends on age and site:
#         logit P(fail) = qlogis(base) + age * (age - 10) + site effect ~ N(0, site_sd)
#       with coefficients from settings$qc_fail_coefs (younger children fail
#       more often by default). This is a table of its own, like any outcome
#       table, keyed by participant_id + session_id.
#
#   apply_missingness(table, qc = NULL, flag_col = "...", mcar = 0, seed = NULL)
#       Set outcome columns of `table` to NA
#         * for visits whose flag in `qc` is 0 (missing at random given age
#           and site), and/or
#         * completely at random with probability `mcar` per value.
#       Identifier columns are never blanked.
# ------------------------------------------------------------------------------

sim_qc_flags <- function(demo, settings, seed = NULL,
                         id_cols = c("participant_id", "session_id")) {
  if (!is.null(seed)) set.seed(seed)
  demo <- unlabel_levels(demo)
  cf   <- settings$qc_fail_coefs
  site_effect <- rnorm(settings$n_sites, 0, cf["site_sd"])
  logit_fail  <- qlogis(cf["base"]) + cf["age"] * (demo$ab_g_dyn__visit_age - 10) +
                 site_effect[demo$ab_g_dyn__design_site]
  fail <- runif(nrow(demo)) < plogis(logit_fail)
  out  <- demo[, id_cols, drop = FALSE]
  out$mr_y_qc__incl__smri__t1_indicator <- as.integer(!fail)
  rownames(out) <- NULL
  out
}

apply_missingness <- function(table, qc = NULL, flag_col = "mr_y_qc__incl__smri__t1_indicator",
                              mcar = 0, seed = NULL,
                              id_cols = c("participant_id", "session_id")) {
  if (!is.null(seed)) set.seed(seed)
  out   <- table
  value_cols <- setdiff(names(out), id_cols)

  if (!is.null(qc)) {
    stopifnot(flag_col %in% names(qc))
    key_t <- do.call(paste, c(out[, id_cols, drop = FALSE], sep = "|"))
    key_q <- do.call(paste, c(qc[, id_cols, drop = FALSE], sep = "|"))
    flag  <- qc[[flag_col]][match(key_t, key_q)]
    drop  <- !is.na(flag) & flag == 0
    out[drop, value_cols] <- NA
  }

  if (mcar > 0) {
    for (col in value_cols) {
      out[[col]][runif(nrow(out)) < mcar] <- NA
    }
  }
  out
}
