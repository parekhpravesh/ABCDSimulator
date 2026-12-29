# ABCDsimulator — ABCD-like synthetic data in base R (version 1)

Simulates longitudinal, family-structured, multi-site datasets that look like
the ABCD Study tabulated data, using the ABCD 7.0 variable names. The design is
**conditional**: demographics are simulated first, then each "outcome block"
(e.g. 68 Desikan cortical thickness ROIs) is drawn from a multivariate normal
model conditional on the demographics, with its residual split into site,
family, twin, subject and visit components.

Requirements: R >= 4.0 and `MASS` (ships with R). For parquet output, either
`nanoparquet` or `arrow`.

## Acknowledgements

The variance-component construction (per-cluster multivariate-normal draws
scaled by variance fractions that sum to a fixed total) and the long-format
longitudinal layout follow the simulation code written for the FEMA and
FEMA-Long papers:

* Parekh P, Fan CC, Frei O, et al. *FEMA: Fast and efficient mixed-effects
  algorithm for large sample whole-brain imaging data.* Human Brain Mapping
  45(2), 2024. https://doi.org/10.1002/hbm.26579 —
  code: https://github.com/parekhpravesh/FEMA
* Parekh P, Parker N, Pecheva D, et al. *FEMA-Long: Modeling unstructured
  covariances for discovery of time-dependent effects in large-scale
  longitudinal datasets.* PLOS Genetics, 2026.
  https://doi.org/10.1371/journal.pgen.1012184 —
  code: https://github.com/parekhpravesh/FEMA-Long
* FEMA itself and its utility functions: https://github.com/cmig-research-group/cmig_tools

Variable names and level labels follow the ABCD Study 7.0 data dictionary
(https://docs.abcdstudy.org/).

This version of code was written with assistance from Claude (Fable 5.1).

## Quick start

The simulator produces **separate tables** that share the keys
`participant_id` + `session_id`: one demographics table, simulated once, and
one table per outcome block simulated from it.

```r
source("R/simulate.R"); source_all("R")
settings <- sim_settings(n_subjects = 11800, n_sites = 21, n_twin_pairs = 800)

# Stage 1: demographics, once
demo <- sim_demographics_table(settings)
write_sim_parquet(demo, "output/demographics.parquet")

# Stage 2: any number of outcome tables, each from the saved demographics
demo <- nanoparquet::read_parquet("output/demographics.parquet")   # reuse later
thk  <- sim_block(demo, desikan_thickness_spec(),   settings, seed = 1)
qst  <- sim_block(demo, questionnaire_spec(settings), settings, seed = 2)
write_sim_parquet(thk, "output/desikan_thickness.parquet")
write_sim_parquet(qst, "output/questionnaire.parquet")

# Or both stages in one call
sim  <- sim_abcd(settings, list(desikan_thickness_spec(), questionnaire_spec(settings)))
write_sim_tables(sim, "output")                       # demographics.parquet, <block>.parquet, truth.rds
wide <- merge_tables(sim$demographics, sim$tables)    # one wide data.frame for modelling
```

`Rscript run_example.R` does the two-stage version and writes the files to
`output/`. `Rscript check_recovery.R` verifies that planted parameters are
recovered and that a table regenerated from the saved demographics file is
identical to the original.

## Output files

`write_sim_parquet(data, file)` writes a parquet file. By default the
integer-coded categorical columns are first converted to factors with the ABCD
7.0 level labels by `label_levels()`, so the categories are stored in the file
and come back as factors in R and as `category` columns in pandas/Arrow:

| Column | Levels |
|---|---|
| `session_id` | ses-00A, ses-02A, … (ordered by visit) |
| `ab_g_stc__cohort_sex` | Male, Female |
| `ab_g_stc__design_famrel` | Single, Sibling, Twin, Triplet |
| `zygosity` | Monozygotic, Dizygotic (NA for non-twins) |
| `ab_g_dyn__design_site` | 1 … n_sites |
| `ab_g_dyn__cohort_edu__cgs` | the five ABCD education labels |
| `ab_g_dyn__cohort_income__hhold__6lvl` | < 25k … > 200k |
| `q_bin_*` | No, Yes |
| `q_cat_*` | Level 1 … Level K |

A saved labelled table can be fed straight back into `sim_block()`: it calls
`unlabel_levels()` to restore the integer codes before conditioning.
`labelled = FALSE` writes the integer codes instead. The planted parameters
(`attr(demo, "truth")`, the block specs, the seeds) cannot be stored in parquet,
so `run_example.R` / `write_sim_tables()` save them as `.rds` files alongside.
The labels live in `abcd_levels` in `R/export.R`.

## Files

| File | Contents |
|---|---|
| `R/settings.R` | `sim_settings()` — every user-adjustable setting, with validation |
| `R/structure.R` | `sim_structure()` — families, twins, sites, scanners, dates, planned visits |
| `R/demographics.R` | `sim_demographics()`, `demo_defaults()` — sex, education, income, genetic PCs, height, weight; `sim_dropout()` — demographic-dependent attrition |
| `R/missingness.R` | `sim_qc_flags()` — imaging QC flag table; `apply_missingness()` — QC-driven and MCAR missing values |
| `R/blocks.R` | `block_spec()`, `block_summary()`, `sim_block()` — the conditional outcome machinery |
| `R/random_blocks.R` | `random_block_spec()` — sample a block's parameters under a seed, optionally around a template; correlation builders |
| `R/defaults_thickness.R` | `desikan_rois` (hand-set template) and `desikan_thickness_spec()` — jittered 68-ROI thickness block |
| `R/defaults_questionnaire.R` | `questionnaire_spec()` — generic continuous/binary/categorical block |
| `R/export.R` | `label_levels()`, `unlabel_levels()`, `write_sim_parquet()`, `write_sim_tables()`, `abcd_levels` — labelled factors and parquet output |
| `R/simulate.R` | `sim_demographics_table()`, `sim_abcd()`, `merge_tables()`, `source_all()` |
| `run_example.R` | end-to-end example |
| `check_recovery.R` | parameter-recovery checks |

## How the simulation works

### 1. Structure (`sim_structure`)

* `n_twin_pairs` families of two twins (MZ with probability `prop_mz`), then
  families of 1–3 children drawn from `family_size_probs`, until `n_subjects`
  is reached.
* Families are nested in `n_sites` sites, with site sizes proportional to
  `site_weights` (equal by default; e.g. `site_weights = c(4, 1, 1, ...)` makes
  site 1 four times larger than the others).
* Each site has one manufacturer (`ab_g_dyn__design_mr__manufact`, drawn from
  `scanner_manufacturer_probs`) and one or more scanners
  (`scanners_per_site_probs`); each visit records the scanner used
  (`ab_g_dyn__design_mr__serial`, e.g. `scanner-07-2`).
* Baseline age ~ Uniform(`age_baseline_range`) and baseline date ~
  Uniform(`baseline_date_range`, the 2016–2018 recruitment window); twins share
  both. Date of birth (`ab_g_stc__cohort_dob`) and visit dates
  (`ab_g_dyn__visit_dtt`) follow from them.
* Visits at `visit_years` (+ N(0, `visit_gap_sd`) jitter after baseline). All
  planned visits are generated here; dropout is applied after the
  demographics exist (next step).

### 2. Demographics (`sim_demographics`)

Simple dependency chain, coefficients in `demo_defaults()`:

| Variable (ABCD 7.0 name) | Coding | Generated from |
|---|---|---|
| `ab_g_stc__cohort_sex` | 1 male, 2 female | Bernoulli(`prop_female`); MZ twins share |
| `ab_g_dyn__cohort_edu__cgs` | 1–5 | family-level, `education_probs` |
| `ab_g_dyn__cohort_income__hhold__6lvl` | 1–6 | family-level latent = education + site effect + noise, cut at `income_probs` quantiles |
| `ab_g_stc__gen_pc__01..` | continuous | family part + individual part; MZ twins identical |
| `ph_y_anthr__height_mean` | inches | age, sex, subject offset, visit noise |
| `ph_y_anthr__weight_mean` | pounds | age, sex, height offset, subject offset, visit noise |

Also carried: `participant_id`, `session_id` (`ses-00A`, `ses-02A`, …),
`visit_number`, `ab_g_stc__design_id__fam`, `ab_g_stc__design_id__birth`,
`ab_g_stc__design_famrel` (0 single / 1 sibling / 2 twin), `zygosity`
(1 MZ / 2 DZ / NA; simulator-only column), `ab_g_stc__cohort_dob`,
`ab_g_dyn__design_site`, `ab_g_dyn__design_mr__manufact`,
`ab_g_dyn__design_mr__serial`, `ab_g_dyn__visit_age` (years), `ab_g_dyn__visit_dtt`.

**Dropout** (`sim_dropout`) is monotone (once a visit is missed, all later
ones are) and depends on demographics: on the logit scale the probability of
staying from one visit to the next is shifted by
`dropout_coefs["income"] * (income − 3.5) + dropout_coefs["education"] * (education − 3)`
plus a site effect with SD `dropout_coefs["site_sd"]`. At the reference
demographics the retention equals `visit_retention`; with the defaults,
~73 % of the lowest-income and ~88 % of the highest-income group reach the
last visit.

### 3. Outcome blocks (`block_spec` + `sim_block`)

For a block with outcomes **Y** (q variables) and conditioning columns **D**
(p numeric columns already in the data):

```
Y = intercept + D %*% coef + E
```

`E` has covariance `resid_cov` and is the sum of independent components, each
an MVN(0, resid_cov) draw at one level of nesting, scaled by a variance
fraction from the settings:

| Component | Shared by | Fraction |
|---|---|---|
| site | all rows at a site | `var_site` |
| scanner | all rows scanned on the same scanner (only with `scanner_effect = TRUE`; otherwise this fraction goes to visit noise) | `var_scanner` |
| family | all rows in a family | `var_family` |
| twin pair | the two twins of a pair (twins only) | `var_twin_mz` or `var_twin_dz` |
| subject | all visits of a participant | `var_subject` (minus the twin fraction for twins) |
| visit | nothing (row-level noise) | `1 - var_site - var_scanner - var_family - var_subject` |

So the total residual variance is always `resid_cov`, and the implied
correlations of residuals are: within subject across visits
`site+family+subject`; siblings `site+family`; DZ twins `site+family+twin_dz`;
MZ twins `site+family+twin_mz`; same site `site`.

Binary and categorical outcomes are simulated as latent continuous values and
thresholded at empirical quantiles so that the realised prevalence / level
proportions equal `target_probs`. Their dependence on the demographics is
inherited from the latent variable.

#### Two ways to specify a block

**Joint form — what you get from real data.** Compute the mean vector and
covariance matrix of `c(cond_vars, vars)` on the real table (one row per
participant-visit) and pass them in; the conditional mean and residual
covariance are derived internally (`B = Σdd⁻¹ Σdy`, `R = Σyy − Σyd Σdd⁻¹ Σdy`).

```r
real <- read.csv("abcd_extract.csv")
vars <- grep("^mr_y_smri__thk__dsk__.*_(lh|rh)_mean$", names(real), value = TRUE)
cond <- c("ab_g_dyn__visit_age", "ab_g_stc__cohort_sex")
s    <- block_summary(real, vars, cond)              # list(mean, cov, n)
thk  <- block_spec("thickness", vars, cond, mean = s$mean, cov = s$cov)
```

Only the summary statistics leave the real data. Whatever demographic columns
you include in the covariance are the ones the block will depend on; anything
left out has no effect. Use the same names and codings as the simulator
(age in years, sex 1/2, income and education as their integer codes).

**Regression form.** Supply `coef` ((1+p) × q, first row intercept) and
`resid_cov` (q × q) directly.

#### Sampling a block's parameters (`random_block_spec`)

For simulation studies that need many different but comparable blocks, the
parameters of a block can themselves be drawn under a seed:

```r
# Template mode: jitter the hand-set thickness table (default for the built-in block)
thk <- desikan_thickness_spec(seed = 7)             # ~5 % log-normal jitter on means, SDs, slopes
thk <- desikan_thickness_spec(seed = 7, jitter = 0) # exact hand-set table

# Any template works: a data.frame with var, mean, sd, one slope column per
# conditioning variable, and optional group / pair columns for the correlation
spec <- random_block_spec("my_block", cond_vars = c("ab_g_dyn__visit_age"),
                          ref_values = c(ab_g_dyn__visit_age = 10),
                          template = my_table, jitter = 0.1, seed = 3)

# Free mode: no template, everything sampled (FEMA-style slopes ~ U(-0.2, 0.2))
spec <- random_block_spec("rand", cond_vars = c("ab_g_dyn__visit_age", "ab_g_stc__cohort_sex"),
                          n_vars = 50, seed = 5, cor_method = "factor",
                          var_type = c(rep("continuous", 40), rep("binary", 5), rep("categorical", 5)))
```

Template mode keeps domain knowledge (which regions are thick, which thin
fastest, which are correlated) and only perturbs the numbers, so every seed
still looks like the real measure. Free mode is for generic variables; its
residual correlation comes from one of four recipes, all positive-definite:
`factor` (k latent factors; clustered structure), `wishart` (unstructured,
`df` controls strength), `block` (random groups), `ar1` (ordered variables).
Whatever was sampled is kept in `spec$generator`, so the truth object stays
complete. The distributions for means, SDs, slopes, prevalences and numbers of
levels are all function arguments that can be replaced.

### 4. Imaging QC flags and missing values (`sim_qc_flags`, `apply_missingness`)

`sim_qc_flags(demo, settings, seed)` returns a table keyed like any outcome
table with `mr_y_qc__incl__smri__t1_indicator` (1 pass / 0 fail). The failure
probability follows `qc_fail_coefs`: `logit P(fail) = qlogis(base) + age * (age − 10) + site effect`,
so by default younger children and some sites fail more often (≈8 % at
baseline, ≈2 % at the 6-year visit).

`apply_missingness(table, qc = qc)` sets all outcome values of a visit to `NA`
where the flag is 0 (missing at random given age and site); `mcar = 0.01`
additionally blanks 1 % of values completely at random. Identifier columns are
never blanked.

### 5. Everything together (`sim_abcd`)

`sim_abcd()` simulates the demographics table, the QC flag table, and then one
table per block, each with its own seed (`settings$seed + block number`), and
returns `list(demographics, qc, tables, truth)`. Blocks named in
`imaging_blocks` (default `"desikan_thickness"`) get the scanner component and
QC-driven missingness; `mcar` applies to every block. Because every outcome table is a function
of the demographics table plus a seed, new tables can be added at any time
without touching the existing ones. A block that must condition on another
block's variables takes `merge_tables(demo, list(other_table))` as its `data`.

## Current limitations (v1)

* Conditioning columns must be numeric; multi-level factors are not
  dummy-coded (site and scanner enter only through their random effects).
* The within-subject covariance across visits is compound-symmetric (one
  subject intercept); no random slopes or unstructured visit covariance.
* No genetic relatedness matrix / additive-genetic component.
* Twin families contain exactly two children; no triplets; siblings' baseline
  ages are independent rather than spaced by birth order.
* Missingness within a visit is either QC-driven (all values of the visit) or
  MCAR; no item-specific MAR mechanisms.
* The built-in thickness numbers are plausible hand-set values, not estimates.

See `TODO.md` for the planned extensions.
