# ------------------------------------------------------------------------------
# defaults_thickness.R
#
# desikan_thickness_spec(): a ready-made block_spec for the 68 Desikan cortical
# thickness ROIs (34 per hemisphere), named as in the ABCD 7.0 data dictionary:
#
#     mr_y_smri__thk__dsk__{roi}__{lh|rh}_mean      (millimetres)
#
# The numbers below are hand-set to be plausible for 9-16 year olds, NOT
# estimates from real data. They are a *template*: desikan_thickness_spec()
# jitters them under a seed (see random_blocks.R), so different seeds give
# different but still brain-like blocks. To use real summary statistics
# instead, compute block_summary(real_data, vars, cond_vars) and pass its
# mean/cov to block_spec(); see README.md.
#
# Model (regression form):
#   thickness_roi = intercept_roi + age_slope_roi * age + sex_effect_roi * sex + residual
#   age in years, sex coded 1 = male, 2 = female (ABCD coding)
#
# Residual covariance = outer(sd, sd) * correlation, where correlation is
#   homologous lh/rh pair:  cor_levels["pair"]
#   same lobe:              cor_levels["group"]
#   otherwise:              cor_levels["base"]
# ------------------------------------------------------------------------------

# ROI code, label, lobe, typical thickness (mm) at age 10, SD, thinning per year
desikan_rois <- data.frame(
  roi   = c("bstmps","cac","cmfrt","cn","er","ff","ic","ins","iprt","itmp","lg",
            "lobfrt","locc","mobfrt","mtmp","pactr","pcc","pcg","pfrt","ph","pob",
            "poctr","pop","prcn","prctr","ptg","ptmp","rac","rmfrt","sfrt","sm",
            "sprt","stmp","ttmp"),
  label = c("Banks of superior temporal sulcus","Caudal anterior cingulate",
            "Caudal middle frontal","Cuneus","Entorhinal","Fusiform",
            "Isthmus cingulate","Insula","Inferior parietal","Inferior temporal",
            "Lingual","Lateral orbitofrontal","Lateral occipital",
            "Medial orbitofrontal","Middle temporal","Paracentral","Pericalcarine",
            "Posterior cingulate","Frontal pole","Parahippocampal","Pars orbitalis",
            "Postcentral","Pars opercularis","Precuneus","Precentral",
            "Pars triangularis","Temporal pole","Rostral anterior cingulate",
            "Rostral middle frontal","Superior frontal","Supramarginal",
            "Superior parietal","Superior temporal","Transverse temporal"),
  lobe  = c("temporal","cingulate","frontal","occipital","temporal","temporal",
            "cingulate","insula","parietal","temporal","occipital","frontal",
            "occipital","frontal","temporal","frontal","occipital","cingulate",
            "frontal","temporal","frontal","parietal","frontal","parietal",
            "frontal","frontal","temporal","cingulate","frontal","frontal",
            "parietal","parietal","temporal","temporal"),
  mean  = c(2.85, 2.95, 2.90, 2.00, 3.45, 2.95, 2.75, 3.25, 2.70, 3.05, 2.15,
            2.95, 2.35, 2.75, 3.15, 2.75, 1.80, 2.85, 3.05, 2.90, 2.90,
            2.30, 2.90, 2.65, 2.85, 2.75, 3.80, 3.15, 2.75, 3.05, 2.85,
            2.45, 3.00, 2.65),
  sd    = c(0.14, 0.18, 0.14, 0.12, 0.28, 0.13, 0.17, 0.16, 0.12, 0.14, 0.12,
            0.15, 0.11, 0.16, 0.13, 0.15, 0.13, 0.15, 0.25, 0.22, 0.20,
            0.12, 0.15, 0.12, 0.13, 0.15, 0.32, 0.21, 0.13, 0.13, 0.12,
            0.12, 0.13, 0.20),
  age_slope = c(-0.035, -0.030, -0.040, -0.020, -0.010, -0.025, -0.025, -0.020,
                -0.045, -0.030, -0.020, -0.030, -0.030, -0.030, -0.035, -0.035,
                -0.010, -0.030, -0.025, -0.015, -0.035, -0.035, -0.040, -0.040,
                -0.035, -0.040, -0.010, -0.030, -0.045, -0.040, -0.045, -0.045,
                -0.035, -0.030),
  stringsAsFactors = FALSE
)

desikan_thickness_spec <- function(seed = 1, jitter = 0.05,
                                   sex_effect = -0.01,   # mm difference for females (sex = 2 vs 1)
                                   cor_levels = c(base = 0.30, group = 0.45, pair = 0.65)) {
  # Thin wrapper around random_block_spec() in template mode. The hand-set
  # table `desikan_rois` is the template; with jitter = 0 it is reproduced
  # exactly, with jitter > 0 (default 5 %) each seed gives a different but
  # still brain-like block. `mean` in the table is the value at age 10, male.
  random_block_spec(name       = "desikan_thickness",
                    cond_vars  = c("ab_g_dyn__visit_age", "ab_g_stc__cohort_sex"),
                    ref_values = c(ab_g_dyn__visit_age = 10, ab_g_stc__cohort_sex = 1),
                    seed       = seed,
                    template   = desikan_template(sex_effect),
                    jitter     = jitter,
                    cor_levels = cor_levels)
}
