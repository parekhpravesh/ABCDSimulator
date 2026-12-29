# ------------------------------------------------------------------------------
# demographics.R
#
# sim_demographics(): add the base demographic layer to the skeleton produced
# by sim_structure(). sim_dropout() (bottom of this file) then removes visits
# depending on these demographics. These variables are simulated with a simple chain of
# dependencies (not from a user-supplied covariance):
#
#   sex          <- independent (MZ twins share sex)
#   education    <- independent, 5 ordered levels
#   income       <- education + site + noise, cut into 6 ordered levels
#   genetic PCs  <- family component + individual component
#                   (MZ twins identical; siblings / DZ twins share the family part)
#   height       <- age + sex + subject-level offset + noise     (inches)
#   weight       <- age + sex + height offset + subject offset   (pounds)
#
# The numeric coefficients live in `demo_defaults()` so they are easy to edit
# or override: sim_demographics(skel, settings, coefs = my_coefs).
#
# Column names follow the ABCD 7.0 data dictionary:
#   ab_g_stc__cohort_sex                  1 male, 2 female
#   ab_g_dyn__cohort_edu__cgs             1..5 highest caregiver education
#   ab_g_dyn__cohort_income__hhold__6lvl  1..6 household income band
#   ab_g_stc__gen_pc__01 ...              genetic principal components
#   ph_y_anthr__height_mean               inches
#   ph_y_anthr__weight_mean               pounds
# ------------------------------------------------------------------------------

demo_defaults <- function() {
  list(
    # income latent score = edu_effect * education + site_effect + N(0, 1),
    # then cut at the quantiles implied by income_probs
    income_edu_effect  = 0.55,
    income_site_sd     = 0.40,
    income_probs       = c(0.15, 0.17, 0.15, 0.13, 0.28, 0.12),  # P(level 1..6)

    # genetic PCs: each PC ~ N(0, 1) overall, with this share from the family
    pc_family_share    = 0.50,

    # height (inches): intercept at age 10 for males, per-year slope,
    # female difference, subject-level SD (stable), visit-level SD (noise)
    height_at_10       = 55.5,
    height_per_year    = 2.3,
    height_female      = 0.3,
    height_subject_sd  = 2.5,
    height_visit_sd    = 0.5,

    # weight (pounds): intercept at age 10 for males, per-year slope,
    # female difference, pounds per inch of (subject-level) height offset,
    # subject-level SD, visit-level SD
    weight_at_10       = 80,
    weight_per_year    = 9,
    weight_female      = -1,
    weight_per_inch    = 3,
    weight_subject_sd  = 15,
    weight_visit_sd    = 3
  )
}

sim_demographics <- function(skel, settings, coefs = demo_defaults()) {
  # One row per participant for the static variables
  first      <- !duplicated(skel$participant_id)
  subj       <- skel[first, c("participant_id", "ab_g_stc__design_id__fam",
                              "ab_g_stc__design_id__birth", "zygosity",
                              "ab_g_dyn__design_site")]
  n_sub      <- nrow(subj)
  fam_index  <- as.integer(factor(subj$ab_g_stc__design_id__fam))
  n_fam      <- max(fam_index)
  is_mz      <- !is.na(subj$zygosity) & subj$zygosity == 1
  birth_index <- as.integer(factor(subj$ab_g_stc__design_id__birth))

  # ---- sex: 1 male, 2 female; MZ twins share sex -------------------------
  sex_birth <- 1L + rbinom(max(birth_index), 1, settings$prop_female)  # one draw per birth ID
  sex       <- 1L + rbinom(n_sub, 1, settings$prop_female)
  sex[is_mz] <- sex_birth[birth_index[is_mz]]

  # ---- caregiver education: family-level, 5 ordered levels ---------------
  edu_fam <- sample(1:5, size = n_fam, replace = TRUE, prob = settings$education_probs)
  edu     <- edu_fam[fam_index]

  # ---- household income: family-level latent score cut into 6 levels -----
  site_effect <- rnorm(settings$n_sites, 0, coefs$income_site_sd)
  site_fam    <- subj$ab_g_dyn__design_site[match(seq_len(n_fam), fam_index)]
  latent_fam  <- coefs$income_edu_effect * scale(edu_fam)[, 1] +
                 site_effect[site_fam] + rnorm(n_fam)
  cuts        <- quantile(latent_fam, probs = cumsum(coefs$income_probs)[-6])
  income_fam  <- as.integer(cut(latent_fam, breaks = c(-Inf, cuts, Inf), labels = FALSE))
  income      <- income_fam[fam_index]

  # ---- genetic PCs: family part + individual part ------------------------
  n_pc <- settings$n_genetic_pcs
  pcs  <- NULL
  if (n_pc > 0) {
    fam_part <- matrix(rnorm(n_fam * n_pc), n_fam, n_pc)[fam_index, , drop = FALSE]
    ind_part <- matrix(rnorm(n_sub * n_pc), n_sub, n_pc)
    # MZ twins: identical genomes, so share the individual part too
    ind_part[is_mz, ] <- ind_part[match(birth_index[is_mz], birth_index), ][, , drop = FALSE]
    pcs <- sqrt(coefs$pc_family_share) * fam_part + sqrt(1 - coefs$pc_family_share) * ind_part
    colnames(pcs) <- sprintf("ab_g_stc__gen_pc__%02d", seq_len(n_pc))
  }

  # ---- subject-level offsets for height and weight -----------------------
  height_offset <- rnorm(n_sub, 0, coefs$height_subject_sd)
  weight_offset <- rnorm(n_sub, 0, coefs$weight_subject_sd)

  static <- data.frame(
    participant_id                       = subj$participant_id,
    ab_g_stc__cohort_sex                 = sex,
    ab_g_dyn__cohort_edu__cgs            = edu,
    ab_g_dyn__cohort_income__hhold__6lvl = income,
    stringsAsFactors = FALSE
  )
  if (!is.null(pcs)) static <- cbind(static, pcs)
  static$height_offset <- height_offset
  static$weight_offset <- weight_offset

  # ---- merge static variables onto the long skeleton ---------------------
  out <- merge(skel, static, by = "participant_id", sort = FALSE)
  out <- out[order(out$participant_id, out$visit_number), ]

  # ---- visit-level height and weight -------------------------------------
  age_c  <- out$ab_g_dyn__visit_age - 10
  female <- out$ab_g_stc__cohort_sex == 2
  n_row  <- nrow(out)

  out$ph_y_anthr__height_mean <- coefs$height_at_10 + coefs$height_per_year * age_c +
    coefs$height_female * female + out$height_offset + rnorm(n_row, 0, coefs$height_visit_sd)

  out$ph_y_anthr__weight_mean <- coefs$weight_at_10 + coefs$weight_per_year * age_c +
    coefs$weight_female * female + coefs$weight_per_inch * out$height_offset +
    out$weight_offset + rnorm(n_row, 0, coefs$weight_visit_sd)

  out$height_offset <- NULL
  out$weight_offset <- NULL
  rownames(out) <- NULL
  out
}

# ------------------------------------------------------------------------------
# sim_dropout(): remove visits with a monotone dropout process (once a
# participant misses a visit, all later visits are missing) whose probability
# depends on demographics. For each visit k > 1,
#
#   logit P(attend k | attended k-1) = qlogis(retention[k] / retention[k-1])
#                                      + income    * (income - 3.5)
#                                      + education * (education - 3)
#                                      + site effect ~ N(0, site_sd)
#
# with the coefficients from settings$dropout_coefs. At the reference values
# (income 3.5, education 3, average site) the marginal retention equals
# settings$visit_retention; wealthier / more educated families are retained
# more often, and sites differ in retention.
# ------------------------------------------------------------------------------
sim_dropout <- function(data, settings) {
  n_visits <- length(settings$visit_years)
  if (n_visits == 1) return(data)
  p_stay <- settings$visit_retention[-1] / settings$visit_retention[-n_visits]
  cf     <- settings$dropout_coefs

  first <- !duplicated(data$participant_id)
  subj  <- data[first, ]
  n_sub <- nrow(subj)

  site_effect <- rnorm(settings$n_sites, 0, cf["site_sd"])
  shift <- cf["income"]    * (subj$ab_g_dyn__cohort_income__hhold__6lvl - 3.5) +
           cf["education"] * (subj$ab_g_dyn__cohort_edu__cgs - 3) +
           site_effect[subj$ab_g_dyn__design_site]

  attend <- matrix(TRUE, nrow = n_sub, ncol = n_visits)
  for (k in seq_len(n_visits)[-1]) {
    p <- plogis(qlogis(p_stay[k - 1]) + shift)
    attend[, k] <- attend[, k - 1] & (runif(n_sub) < p)
  }

  keep <- attend[cbind(match(data$participant_id, subj$participant_id), data$visit_number)]
  out  <- data[keep, ]
  rownames(out) <- NULL
  out
}
