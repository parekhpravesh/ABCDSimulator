# ------------------------------------------------------------------------------
# export.R
#
# label_levels():   convert the integer-coded categorical columns of a simulated
#                   dataset into factors with the ABCD 7.0 level labels, so that
#                   the categories travel with the data (parquet, RDS, ...).
#                   Columns created by questionnaire_spec() (q_bin_*, q_cat_*)
#                   are labelled too. The integer-coded version is better for
#                   modelling; the labelled version is better for sharing.
#
# write_sim_parquet(): write a simulated dataset (labelled by default) to a
#                   parquet file with nanoparquet, or arrow if nanoparquet is
#                   not installed. Factors are stored with their levels, so
#                   R, Python/pandas and Arrow readers all recover the
#                   categories.
#
# abcd_levels:      the level labels, kept in one place for editing.
# ------------------------------------------------------------------------------

abcd_levels <- list(
  ab_g_stc__cohort_sex = c(`1` = "Male", `2` = "Female"),
  ab_g_stc__design_famrel = c(`0` = "Single", `1` = "Sibling", `2` = "Twin", `3` = "Triplet"),
  zygosity = c(`1` = "Monozygotic", `2` = "Dizygotic"),
  ab_g_dyn__cohort_edu__cgs = c(`1` = "Up to high school (No diploma)",
                                `2` = "High school diploma/GED",
                                `3` = "Some college",
                                `4` = "Bachelor's degree",
                                `5` = "Graduate school or professional degree"),
  ab_g_dyn__cohort_income__hhold__6lvl = c(`1` = "< 25k", `2` = "25k to 50k",
                                           `3` = "50k to 75k", `4` = "75k to 100k",
                                           `5` = "100k to 200k", `6` = "> 200k"),
  ab_g_dyn__design_mr__manufact = c(`1` = "GE", `2` = "Philips", `3` = "Siemens"),
  mr_y_qc__incl__smri__t1_indicator = c(`0` = "No", `1` = "Yes")
)

# Turn an integer-coded column into a factor using a named vector of labels
# (names = codes). Codes without a label are kept as their number.
code_to_factor <- function(x, labels) {
  lev <- sort(unique(c(as.integer(names(labels)), x[!is.na(x)])))
  lab <- ifelse(as.character(lev) %in% names(labels), labels[as.character(lev)], as.character(lev))
  factor(x, levels = lev, labels = lab)
}

label_levels <- function(data) {
  out <- data

  for (col in names(abcd_levels)) {
    if (col %in% names(out)) out[[col]] <- code_to_factor(out[[col]], abcd_levels[[col]])
  }

  # site: factor with one level per site number
  if ("ab_g_dyn__design_site" %in% names(out)) {
    out$ab_g_dyn__design_site <- factor(out$ab_g_dyn__design_site)
  }

  # session: levels ordered by the year embedded in the label (ses-00A, ses-02A, ...)
  if ("session_id" %in% names(out) && !is.factor(out$session_id)) {
    lev <- unique(out$session_id)
    lev <- lev[order(as.integer(gsub("\\D", "", lev)))]
    out$session_id <- factor(out$session_id, levels = lev)
  }

  # questionnaire block: binary as No/Yes, categorical as "Level k"
  for (col in grep("^q_bin_", names(out), value = TRUE)) {
    out[[col]] <- factor(out[[col]], levels = c(0, 1), labels = c("No", "Yes"))
  }
  for (col in grep("^q_cat_", names(out), value = TRUE)) {
    k <- max(out[[col]], na.rm = TRUE)
    out[[col]] <- factor(out[[col]], levels = seq_len(k), labels = paste("Level", seq_len(k)))
  }

  attr(out, "truth") <- attr(data, "truth")
  out
}

# Inverse of label_levels(): factor columns back to the integer codes used for
# simulation and modelling. Columns that are already numeric are untouched, so
# it is safe to call on any table.
unlabel_levels <- function(data) {
  out <- data
  for (col in names(abcd_levels)) {
    if (col %in% names(out) && is.factor(out[[col]])) {
      labels <- abcd_levels[[col]]
      codes  <- as.integer(names(labels))[match(as.character(out[[col]]), labels)]
      # levels that were plain numbers (no label) map to themselves
      unl    <- is.na(codes) & !is.na(out[[col]])
      codes[unl] <- as.integer(as.character(out[[col]][unl]))
      out[[col]] <- codes
    }
  }
  if (is.factor(out$ab_g_dyn__design_site)) {
    out$ab_g_dyn__design_site <- as.integer(as.character(out$ab_g_dyn__design_site))
  }
  if (is.factor(out$session_id)) out$session_id <- as.character(out$session_id)
  for (col in grep("^q_bin_", names(out), value = TRUE)) {
    if (is.factor(out[[col]])) out[[col]] <- as.integer(out[[col]]) - 1L
  }
  for (col in grep("^q_cat_", names(out), value = TRUE)) {
    if (is.factor(out[[col]])) out[[col]] <- as.integer(out[[col]])
  }
  attr(out, "truth") <- attr(data, "truth")
  out
}

# Write every table of a sim_abcd() result:
#   <dir>/demographics.parquet, <dir>/qc_flags.parquet, <dir>/<block name>.parquet, <dir>/truth.rds
write_sim_tables <- function(sim, dir = ".", labelled = TRUE) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  write_sim_parquet(sim$demographics, file.path(dir, "demographics.parquet"), labelled)
  if (!is.null(sim$qc)) write_sim_parquet(sim$qc, file.path(dir, "qc_flags.parquet"), labelled)
  for (nm in names(sim$tables)) {
    write_sim_parquet(sim$tables[[nm]], file.path(dir, paste0(nm, ".parquet")), labelled)
  }
  saveRDS(sim$truth, file.path(dir, "truth.rds"))
  invisible(dir)
}

write_sim_parquet <- function(data, file, labelled = TRUE) {
  if (labelled) data <- label_levels(data)
  attr(data, "truth") <- NULL          # parquet cannot carry the R attribute; save it separately
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    nanoparquet::write_parquet(data, file)
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    arrow::write_parquet(data, file)
  } else {
    stop("write_sim_parquet(): install either the 'nanoparquet' or the 'arrow' package")
  }
  invisible(file)
}
