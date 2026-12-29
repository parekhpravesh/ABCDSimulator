# ------------------------------------------------------------------------------
# run_example.R
#
# End-to-end example in two stages:
#
#   Stage 1  simulate the demographics table once and save it.
#   Stage 2  simulate outcome tables (imaging QC flags; 68 Desikan thickness
#            ROIs with scanner effect and QC-driven missingness; a generic
#            questionnaire block) from the saved demographics, each written as
#            its own parquet file keyed by participant_id + session_id.
#
# Run from the project folder:  Rscript run_example.R
# ------------------------------------------------------------------------------

source("R/simulate.R")
source_all("R")

out_dir  <- "output"
settings <- sim_settings(n_subjects = 11800, seed = 20260101)
print(settings)

# ---- Stage 1: demographics ---------------------------------------------------
demographics <- sim_demographics_table(settings)
dir.create(out_dir, showWarnings = FALSE)
write_sim_parquet(demographics, file.path(out_dir, "demographics.parquet"))
saveRDS(attr(demographics, "truth"), file.path(out_dir, "demographics_truth.rds"))
cat(sprintf("Demographics: %d rows x %d columns\n", nrow(demographics), ncol(demographics)))
print(table(demographics$session_id))

# ---- Stage 2: outcome tables from the saved demographics ---------------------
# Reading the file back shows that a saved table (with labelled factors) can be
# reused directly; sim_block() converts labels back to codes as needed.
demo <- nanoparquet::read_parquet(file.path(out_dir, "demographics.parquet"))

# Imaging QC flags (T1 pass/fail depending on age and site), its own table
qc <- sim_qc_flags(demo, settings, seed = 10)
write_sim_parquet(qc, file.path(out_dir, "qc_flags.parquet"))
cat(sprintf("QC flags:     %d rows, %.1f%% fail T1 QC\n", nrow(qc),
            100 * mean(qc$mr_y_qc__incl__smri__t1_indicator == 0)))

# Imaging block: scanner effect on, values blanked where T1 QC failed
thk_spec <- desikan_thickness_spec()
thk      <- sim_block(demo, thk_spec, settings, seed = 1, scanner_effect = TRUE)
thk      <- apply_missingness(thk, qc = qc)
write_sim_parquet(thk, file.path(out_dir, "desikan_thickness.parquet"))
cat(sprintf("Thickness:    %d rows x %d columns, %d visits set to NA by QC\n",
            nrow(thk), ncol(thk), sum(is.na(thk[[3]]))))

qst_spec <- questionnaire_spec(settings)
qst      <- sim_block(demo, qst_spec, settings, seed = 2)
write_sim_parquet(qst, file.path(out_dir, "questionnaire.parquet"))
cat(sprintf("Questionnaire: %d rows x %d columns\n", nrow(qst), ncol(qst)))

saveRDS(list(thickness = thk_spec, questionnaire = qst_spec),
        file.path(out_dir, "blocks_truth.rds"))

print(thk[1:4, 1:5])

# ---- The same in one call --------------------------------------------------
# sim <- sim_abcd(settings, list(desikan_thickness_spec(), questionnaire_spec(settings)),
#                 imaging_blocks = "desikan_thickness", mcar = 0)
# write_sim_tables(sim, "output")   # demographics, qc_flags, <block>.parquet, truth.rds
# wide <- merge_tables(sim$demographics, sim$tables)   # one wide data.frame for modelling

# ---- Using real summary statistics instead of the built-in defaults -----------
#   real <- read.csv("my_abcd_extract.csv")     # one row per participant-visit
#   vars <- grep("^mr_y_smri__thk__dsk__.*_(lh|rh)_mean$", names(real), value = TRUE)
#   cond <- c("ab_g_dyn__visit_age", "ab_g_stc__cohort_sex")
#   s    <- block_summary(real, vars, cond)
#   spec <- block_spec("thickness_real", vars, cond, mean = s$mean, cov = s$cov)
#   thk  <- sim_block(demo, spec, settings, seed = 3)
# Only the mean vector and covariance matrix are needed from the real data.
