# ------------------------------------------------------------------------------
# simulate.R
#
# Two-stage design:
#
#   1. sim_demographics_table(settings)
#        structure + demographics -> ONE table, one row per participant-visit.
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
#                    $tables[[block name]]  one table per block
#                    $truth                 settings, coefficients, specs, seeds
#   merge_tables() join the demographics and any outcome tables into one wide
#                  data.frame (for modelling).
#   source_all()   source every file in R/ in the right order.
# ------------------------------------------------------------------------------

source_all <- function(dir = "R") {
  for (f in c("settings.R", "structure.R", "demographics.R", "blocks.R",
              "random_blocks.R", "defaults_thickness.R", "defaults_questionnaire.R", "export.R",
              "simulate.R")) {
    source(file.path(dir, f))
  }
}

sim_demographics_table <- function(settings = sim_settings(), coefs = demo_defaults()) {
  set.seed(settings$seed)
  data <- sim_structure(settings)
  data <- sim_demographics(data, settings, coefs = coefs)
  attr(data, "truth") <- list(settings = settings, coefs = coefs)
  data
}

sim_abcd <- function(settings = sim_settings(), blocks = list(), coefs = demo_defaults()) {
  demographics <- sim_demographics_table(settings, coefs)

  # one seed per block, derived from the master seed
  blocks <- Filter(Negate(is.null), blocks)
  seeds  <- settings$seed + seq_along(blocks)
  tables <- vector("list", length(blocks))
  for (i in seq_along(blocks)) {
    stopifnot(inherits(blocks[[i]], "block_spec"))
    tables[[i]] <- sim_block(demographics, blocks[[i]], settings, seed = seeds[i])
  }
  names(tables) <- vapply(blocks, function(b) b$name, character(1))
  if (anyDuplicated(names(tables))) stop("sim_abcd(): block names must be unique")

  list(demographics = demographics,
       tables       = tables,
       truth        = list(settings = settings, coefs = coefs,
                           blocks = blocks, block_seeds = seeds))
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
