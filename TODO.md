# To-do list

Ordered roughly by effort within each group. Items marked (v1 limitation) are
listed in the README.

## Small (a setting or a few lines)

- [ ] **Realistic default site sizes**: replace equal `site_weights` with the
      baseline counts per site from the ABCD documentation.
- [ ] **Sibling age gaps**: siblings in the same family are currently drawn with
      independent baseline ages; enrol them together but born 1–2 years apart,
      keeping both within `age_baseline_range`.
- [ ] **Triplets and twins with extra siblings**: allow birth sets of size 3
      (`ab_g_stc__design_famrel = 3`) and twin families with additional
      singleton children.
- [ ] **More static demographics**: race/ethnicity (`ab_g_stc__cohort_ethnrace__leg`)
      with site-dependent proportions; caregiver partnership/employment
      (`ab_g_dyn__cohort_prtnrshp__employ`); propensity weight
      (`ab_g_stc__cohort_acsps`). Same pattern as income.
- [ ] **Calibrate marginal retention**: `visit_retention` currently holds at the
      reference demographics; the realised marginal is ~1–2 % higher because
      of the logit nonlinearity. Solve for the intercept numerically if exact
      marginals matter.
- [ ] **Scanner changes over time**: scanners currently vary per visit within a
      site at random; model upgrades (a scanner replaced after a date) and
      software versions (`ab_g_dyn__design_mr__software`).
- [ ] **Manufacturer-level effect**: add a manufacturer component (coarser than
      scanner) to imaging blocks, or a manufacturer shift in the block mean.
- [ ] **Half-year remote visits** (`ses-00M`, `ses-01A`, …) for questionnaire-only
      tables, with their own retention.

## Medium (needs a design decision)

- [ ] **Random slopes / unstructured visit covariance** (FEMA-Long style):
      replace the single subject intercept by a visit × visit covariance for
      the subject component, Kronecker-combined with the cross-variable
      residual covariance; allow a user-supplied visit correlation matrix.
- [ ] **Non-Gaussian margins** (full Gaussian copula): a `marginal` argument on
      `block_spec()` with a quantile function per variable, applied as
      `F⁻¹(Φ((y − μ)/σ))` after the latent draw. Document that the spec then
      describes the latent variable and that Pearson correlations attenuate.
- [ ] **Nonlinear age effects**: allow `cond_vars` entries such as `age^2`,
      `age:sex`, or a spline basis of age built on the fly, so blocks can carry
      curvature and interactions; the real-data covariance would then include
      the same derived columns.
- [ ] **Categorical conditioning**: dummy-code multi-level factors (site,
      race/ethnicity) inside `sim_block()` so that a real-data covariance can
      include them.
- [ ] **Item-level MAR missingness**: per-variable missingness depending on
      demographics (e.g. questionnaire non-response rising with age or falling
      with education), beyond the whole-visit QC mechanism.
- [ ] **Other QC flags**: dMRI, rs-fMRI and task-fMRI inclusion indicators with
      their own (correlated) failure probabilities, to support multi-modality
      tables.
- [ ] **Templates for other measures**: surface area, volume, subcortical
      volumes, DTI FA, rs-fMRI connectivity — the same `random_block_spec()`
      template mechanism with hand-set or real-data tables.
- [ ] **Exporter for FEMA**: write the design matrix and outcome files in the
      layout `FEMA_fit` / `FEMA_wrapper` expect, directly from the tables.

## Larger

- [ ] **Genetic relatedness**: a kinship / GRM-like matrix consistent with the
      family and zygosity structure (MZ 1, DZ/sibling 0.5, unrelated ~0 with
      noise), an additive-genetic (A) variance component in `sim_block()`, and
      export of the matrix (`pihat`) for FEMA.
- [ ] **Realistic demographic defaults** from published ABCD marginals
      (income, education, race/ethnicity by site; height/weight growth curves
      by sex) instead of hand-set coefficients.
- [ ] **Time-dependent effects**: let a block's slopes change with age (spline
      × covariate interactions), which is the use case of FEMA-Long.
- [ ] **Package structure**: convert to an R package with roxygen
      documentation, unit tests (`check_recovery.R` is the seed), and a
      vignette; add a `NEWS.md`.
- [ ] **Python port** or a thin Python reader that reconstructs the truth
      object alongside the parquet tables.
