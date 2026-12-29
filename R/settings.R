# ------------------------------------------------------------------------------
# settings.R
#
# sim_settings(): collect and validate every user-adjustable setting of the
# ABCD-like simulator in one place. All other functions take the returned list
# as their `settings` argument, so changing a default here changes it everywhere.
#
# Every argument has a default that gives an ABCD-like cohort; pass only the
# ones you want to change, e.g. sim_settings(n_subjects = 2000, n_sites = 5).
# ------------------------------------------------------------------------------

sim_settings <- function(
    # ---- cohort size and nesting ------------------------------------------
    n_subjects          = 11800,            # total number of participants
    n_sites             = 21,               # number of assessment sites
    site_weights        = NULL,             # relative size of each site (length n_sites);
                                            # NULL = equal sizes. Families are allocated to
                                            # sites with probability proportional to the weights.
    family_size_probs   = c(0.80, 0.17, 0.03), # P(1, 2, 3 children) for non-twin families
    n_twin_pairs        = 800,              # number of twin pairs (each pair = one family of 2)
    prop_mz             = 0.40,             # proportion of twin pairs that are monozygotic

    # ---- demographics -----------------------------------------------------
    prop_female         = 0.48,             # proportion of participants that are female
    age_baseline_range  = c(9.0, 10.99),    # baseline age drawn uniformly in this range (years)
    education_probs     = c(0.05, 0.10, 0.25, 0.30, 0.30), # P(caregiver education level 1..5)
    n_genetic_pcs       = 10,               # number of genetic principal components to simulate

    # ---- scanners (one or more per site) ----------------------------------
    scanner_manufacturer_probs = c(GE = 0.25, Philips = 0.15, Siemens = 0.60), # per site
    scanners_per_site_probs    = c(0.80, 0.20),   # P(1, 2, ... scanners at a site)

    # ---- dates ------------------------------------------------------------
    baseline_date_range = as.Date(c("2016-09-01", "2018-10-15")), # recruitment window

    # ---- visits -----------------------------------------------------------
    visit_years         = c(0, 2, 4, 6),    # planned years since baseline for each visit
    visit_gap_sd        = 0.15,             # SD (years) of jitter around the planned visit time
    visit_retention     = c(1.00, 0.90, 0.85, 0.80), # P(subject still in study at each visit)
                                            # (marginal, for a participant at the reference
                                            # demographics; see dropout_coefs)
    # Dropout depends on demographics: on the logit scale, the probability of
    # staying from one visit to the next is shifted by
    #   income * (income - 3.5) + education * (education - 3) + site effect ~ N(0, site_sd)
    dropout_coefs       = c(income = 0.15, education = 0.10, site_sd = 0.30),

    # ---- imaging QC: P(T1 fails QC) at the reference age, with age and site effects
    #   logit P(fail) = qlogis(base) + age * (age - 10) + site effect ~ N(0, site_sd)
    qc_fail_coefs       = c(base = 0.08, age = -0.25, site_sd = 0.30),

    # ---- variance decomposition of the residual of every outcome block ----
    # Fractions of the residual variance attributable to each level. They must
    # satisfy var_site + var_scanner + var_family + var_subject <= 1; the
    # remainder is visit-level noise. var_scanner is used only by blocks that
    # declare a scanner effect (sim_block(..., scanner_effect = TRUE)); for
    # other blocks it is added to the visit-level noise. For twins, var_twin_* is carved out of var_subject so
    # that the total variance is unchanged and twins become more alike.
    var_site            = 0.05,
    var_scanner         = 0.03,             # scanner within site (imaging-type blocks)
    var_family          = 0.15,
    var_subject         = 0.40,
    var_twin_dz         = 0.10,
    var_twin_mz         = 0.25,

    # ---- generic questionnaire block (see defaults_questionnaire.R) -------
    n_continuous        = 10,
    n_binary            = 5,
    binary_prevalence   = 0.30,             # target prevalence of each binary variable
    n_categorical       = 3,
    categorical_levels  = c(3, 4, 5),       # number of levels of each categorical variable

    # ---- reproducibility --------------------------------------------------
    seed                = 20260101
) {
  # ---- checks -------------------------------------------------------------
  stopifnot(
    n_subjects > 2 * n_twin_pairs,
    n_sites >= 1,
    is.null(site_weights) || (length(site_weights) == n_sites && all(site_weights > 0)),
    abs(sum(family_size_probs) - 1) < 1e-8,
    prop_mz >= 0, prop_mz <= 1,
    prop_female >= 0, prop_female <= 1,
    length(age_baseline_range) == 2, diff(age_baseline_range) > 0,
    abs(sum(education_probs) - 1) < 1e-8,
    n_genetic_pcs >= 0,
    length(visit_years) == length(visit_retention),
    visit_years[1] == 0, visit_retention[1] == 1,
    all(diff(visit_years) > 0),
    all(diff(visit_retention) <= 0),
    var_site >= 0, var_family >= 0, var_subject >= 0,
    var_site + var_scanner + var_family + var_subject <= 1,
    var_scanner >= 0,
    abs(sum(scanner_manufacturer_probs) - 1) < 1e-8, length(scanner_manufacturer_probs) == 3,
    abs(sum(scanners_per_site_probs) - 1) < 1e-8,
    inherits(baseline_date_range, "Date"), length(baseline_date_range) == 2,
    all(c("income", "education", "site_sd") %in% names(dropout_coefs)),
    all(c("base", "age", "site_sd") %in% names(qc_fail_coefs)),
    qc_fail_coefs["base"] > 0, qc_fail_coefs["base"] < 1,
    var_twin_dz <= var_subject, var_twin_mz <= var_subject,
    length(categorical_levels) == n_categorical,
    all(categorical_levels >= 2)
  )

  settings <- list(
    n_subjects         = n_subjects,
    n_sites            = n_sites,
    site_weights       = site_weights,
    family_size_probs  = family_size_probs,
    n_twin_pairs       = n_twin_pairs,
    prop_mz            = prop_mz,
    prop_female        = prop_female,
    age_baseline_range = age_baseline_range,
    education_probs    = education_probs,
    n_genetic_pcs      = n_genetic_pcs,
    scanner_manufacturer_probs = scanner_manufacturer_probs,
    scanners_per_site_probs    = scanners_per_site_probs,
    baseline_date_range = baseline_date_range,
    dropout_coefs      = dropout_coefs,
    qc_fail_coefs      = qc_fail_coefs,
    visit_years        = visit_years,
    visit_gap_sd       = visit_gap_sd,
    visit_retention    = visit_retention,
    var_site           = var_site,
    var_scanner        = var_scanner,
    var_family         = var_family,
    var_subject        = var_subject,
    var_twin_dz        = var_twin_dz,
    var_twin_mz        = var_twin_mz,
    n_continuous       = n_continuous,
    n_binary           = n_binary,
    binary_prevalence  = binary_prevalence,
    n_categorical      = n_categorical,
    categorical_levels = categorical_levels,
    seed               = seed
  )
  class(settings) <- c("sim_settings", "list")
  settings
}

# Short printout so that print(settings) is readable
print.sim_settings <- function(x, ...) {
  cat("ABCD-like simulation settings\n")
  for (nm in names(x)) {
    cat(sprintf("  %-20s %s\n", nm, paste(format(x[[nm]]), collapse = " ")))
  }
  invisible(x)
}
