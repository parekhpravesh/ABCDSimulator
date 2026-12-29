# ------------------------------------------------------------------------------
# simulate.R
#
# Two-stage design:
#
#   1. sim_demographics_table(settings)
#        structure + demographics + dropout -> ONE table, one row per
#        observed participant-visit.
#        Simulate it once, save it, and reuse it for every outcome table.
#
#   2. sim_block(demographics, spec, settings, seed)
#        (in blocks.R) one outcome table per block_spec, keyed by
#        participant_id + session_id, conditioned on columns of the
#        demographics table. Each call has its own seed, so new tables can be
#        added later without changing the demographics or existing tables.
#
#   sim_abcd()     convenience wrapper that does both and returns a list:
#                    $demographics          the demographics table
#                    $qc                    imaging QC flags, one row per visit
#                    $tables[[block name]]  one table per block (imaging blocks
#                                           get a scanner effect and NA where QC fails)
#                    $truth                 settings, coefficients, specs, seeds
#   merge_tables() join the demographics and any outcome tables into one wide
#                  data.frame (for modelling).
#   source_all()   source every file in R/ in the right order.
# ------------------------------------------------------------------------------

source_all <- function(dir = "R") {
  for (f in c("settings.R", "structure.R", "demographics.R", "blocks.R",
              "random_blocks.R", "defaults_thickness.R", "defaults_questionnaire.R", "export.R",
              "missingness.R",
              "simulate.R")) {
    source(file.path(dir, f))
  }
}

sim_demographics_table <- function(settings = sim_settings(), coefs = demo_defaults()) {
  set.seed(settings$seed)
  data <- sim_structure(settings)                       # all planned visits
  data <- sim_demographics(data, settings, coefs = coefs)
  data <- sim_dropout(data, settings)                   # dropout depends on demographics
  attr(data, "truth") <- list(settings = settings, coefs = coefs)
  data
}

# imaging_blocks  names of blocks that are imaging tables: they get the scanner
#                 variance component and are blanked where the T1 QC flag is 0
# mcar            probability of a missing value, applied to every outcome table
sim_abcd <- function(settings = sim_settings(), blocks = list(), coefs = demo_defaults(),
                     imaging_blocks = "desikan_thickness", mcar = 0) {
  demographics <- sim_demographics_table(settings, coefs)
  qc           <- sim_qc_flags(demographics, settings, seed = settings$seed)

  # one seed per block, derived from the master seed
  blocks <- Filter(Negate(is.null), blocks)
  names(blocks) <- vapply(blocks, function(b) b$name, character(1))
  if (anyDuplicated(names(blocks))) stop("sim_abcd(): block names must be unique")
  seeds  <- settings$seed + seq_along(blocks)
  tables <- vector("list", length(blocks))
  for (i in seq_along(blocks)) {
    stopifnot(inherits(blocks[[i]], "block_spec"))
    imaging <- names(blocks)[i] %in% imaging_blocks
    tb <- sim_block(demographics, blocks[[i]], settings, seed = seeds[i], scanner_effect = imaging)
    tb <- apply_missingness(tb, qc = if (imaging) qc else NULL, mcar = mcar, seed = seeds[i])
    tables[[i]] <- tb
  }
  names(tables) <- names(blocks)

  list(demographics = demographics,
       qc           = qc,
       tables       = tables,
       truth        = list(settings = settings, coefs = coefs, blocks = blocks,
                           block_seeds = seeds, imaging_blocks = imaging_blocks, mcar = mcar))
}

# Join the demographics with outcome tables on participant_id + session_id
merge_tables <- function(demographics, tables, id_cols = c("participant_id", "session_id")) {
  out <- demographics
  for (tb in tables) {
    out <- merge(out, tb, by = id_cols, all.x = TRUE, sort = FALSE)
  }
  out <- out[order(out$participant_id, out$visit_number), ]
  rownames(out) <- NULL
  out
}
