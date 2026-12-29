# ------------------------------------------------------------------------------
# structure.R
#
# sim_structure(): build the study skeleton.
#
#   1. Participants are grouped into families (twin pairs first, then families
#      of 1-3 singletons/siblings drawn from settings$family_size_probs).
#   2. Families are nested within sites, with site sizes proportional to
#      settings$site_weights (equal by default). Each site has one or more
#      scanners of one manufacturer.
#   3. Each participant gets a baseline age and a baseline date (hence a date
#      of birth; twins share both). The skeleton is expanded to one row per
#      (participant, planned visit) with age and date at that visit, and the
#      scanner used at that visit.
#
#   Dropout is NOT applied here, because it depends on demographics; see
#   sim_dropout() in demographics.R.
#
# Returns a long data.frame with one row per planned visit and the columns:
#   participant_id                 "sub-0000001", ...
#   session_id                     "ses-00A", "ses-02A", ... (built from visit_years)
#   visit_number                   1, 2, ...
#   ab_g_stc__design_id__fam       family ID
#   ab_g_stc__design_id__birth     birth ID: shared by the two members of a twin pair,
#                                  otherwise unique to the participant
#   ab_g_stc__design_famrel        0 single, 1 sibling, 2 twin
#   zygosity                       1 MZ, 2 DZ, NA for non-twins
#   ab_g_stc__cohort_dob           date of birth
#   ab_g_dyn__design_site          site number 1..n_sites
#   ab_g_dyn__design_mr__manufact  1 GE, 2 Philips, 3 Siemens (one per site)
#   ab_g_dyn__design_mr__serial    scanner ID used at that visit, e.g. "scanner-07-2"
#   ab_g_dyn__visit_age            age in years at that visit
#   ab_g_dyn__visit_dtt            date of that visit
# ------------------------------------------------------------------------------

sim_structure <- function(settings) {
  n_sub    <- settings$n_subjects
  n_twin   <- settings$n_twin_pairs
  n_single <- n_sub - 2 * n_twin           # participants that are not twins

  # ---- 1. family membership ----------------------------------------------
  # Twin families: n_twin families of exactly two children.
  fam_twin <- rep(seq_len(n_twin), each = 2)

  # Non-twin families: draw family sizes until we have at least n_single
  # children, then trim the last family so the total is exact.
  sizes <- sample(seq_along(settings$family_size_probs),
                  size = n_single, replace = TRUE,
                  prob = settings$family_size_probs)
  sizes <- sizes[cumsum(sizes) - sizes < n_single]      # keep families that start before n_single
  sizes[length(sizes)] <- n_single - sum(sizes[-length(sizes)])
  fam_single <- rep(seq_along(sizes), times = sizes) + n_twin

  family_id <- c(fam_twin, fam_single)
  n_fam     <- n_twin + length(sizes)

  # Relationship code: 2 twin; 1 sibling (non-twin family with > 1 child); 0 single
  fam_size <- table(family_id)[as.character(family_id)]
  famrel   <- ifelse(family_id <= n_twin, 2L, ifelse(fam_size > 1, 1L, 0L))

  # Zygosity for twin pairs, NA otherwise
  zyg_pair <- sample(c(1L, 2L), size = n_twin, replace = TRUE,
                     prob = c(settings$prop_mz, 1 - settings$prop_mz))
  zygosity <- rep(NA_integer_, n_sub)
  zygosity[family_id <= n_twin] <- zyg_pair[family_id[family_id <= n_twin]]

  # Birth ID: shared within a twin pair, unique otherwise
  birth_id <- ifelse(family_id <= n_twin,
                     family_id,
                     n_twin + seq_len(n_sub))

  # ---- 2. sites and scanners ---------------------------------------------
  # Unequal site sizes come from settings$site_weights (NULL = equal)
  site_of_family <- sample(seq_len(settings$n_sites), size = n_fam, replace = TRUE,
                           prob = settings$site_weights)
  site_id        <- site_of_family[family_id]

  # One manufacturer per site; one or more scanners per site
  manufact_site <- sample(1:3, settings$n_sites, replace = TRUE,
                          prob = settings$scanner_manufacturer_probs)
  n_scanners    <- sample(seq_along(settings$scanners_per_site_probs), settings$n_sites,
                          replace = TRUE, prob = settings$scanners_per_site_probs)

  # ---- 3. baseline age and date (twins share both) -----------------------
  age0_family <- runif(n_fam, settings$age_baseline_range[1], settings$age_baseline_range[2])
  age0        <- runif(n_sub, settings$age_baseline_range[1], settings$age_baseline_range[2])
  age0[family_id <= n_twin] <- age0_family[family_id[family_id <= n_twin]]

  date_range  <- as.numeric(settings$baseline_date_range)
  date0_family <- runif(n_fam, date_range[1], date_range[2])
  date0       <- runif(n_sub, date_range[1], date_range[2])
  date0[family_id <= n_twin] <- date0_family[family_id[family_id <= n_twin]]
  date0 <- as.Date(round(date0), origin = "1970-01-01")
  dob   <- date0 - round(age0 * 365.25)

  subjects <- data.frame(
    participant_id                = sprintf("sub-%07d", seq_len(n_sub)),
    ab_g_stc__design_id__fam      = sprintf("fam-%06d", family_id),
    ab_g_stc__design_id__birth    = sprintf("birth-%07d", birth_id),
    ab_g_stc__design_famrel       = famrel,
    zygosity                      = zygosity,
    ab_g_stc__cohort_dob          = dob,
    ab_g_dyn__design_site         = site_id,
    ab_g_dyn__design_mr__manufact = manufact_site[site_id],
    age_baseline                  = age0,
    stringsAsFactors = FALSE
  )

  # ---- 4. expand to planned visits ---------------------------------------
  n_visits <- length(settings$visit_years)

  # Years since baseline at each visit, with jitter after baseline
  years_since <- matrix(rep(settings$visit_years, each = n_sub), nrow = n_sub)
  if (n_visits > 1) {
    years_since[, -1] <- years_since[, -1] + rnorm(n_sub * (n_visits - 1), 0, settings$visit_gap_sd)
  }

  session_labels <- sprintf("ses-%02dA", round(settings$visit_years))

  long <- subjects[rep(seq_len(n_sub), times = n_visits), ]
  long$visit_number        <- rep(seq_len(n_visits), each = n_sub)
  long$session_id          <- session_labels[long$visit_number]
  long$ab_g_dyn__visit_age <- long$age_baseline + as.vector(years_since)
  long$ab_g_dyn__visit_dtt <- long$ab_g_stc__cohort_dob + round(long$ab_g_dyn__visit_age * 365.25)
  long$age_baseline <- NULL

  # Scanner used at each visit: one of the site's scanners, chosen per visit
  which_scanner <- ceiling(runif(nrow(long)) * n_scanners[long$ab_g_dyn__design_site])
  long$ab_g_dyn__design_mr__serial <- sprintf("scanner-%02d-%d", long$ab_g_dyn__design_site, which_scanner)

  # Order rows by participant then visit
  long <- long[order(long$participant_id, long$visit_number), ]
  rownames(long) <- NULL

  # Put identifier columns first
  first <- c("participant_id", "session_id", "visit_number")
  long[, c(first, setdiff(names(long), first))]
}
