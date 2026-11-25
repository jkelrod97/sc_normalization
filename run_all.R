# =====================================================================
# Run the analysis for every dataset (or just some)
#
# Each dataset's preparation notebook (notebooks/prep/) must be run first.
# For each dataset, this renders notebooks/analysis.Rmd, which produces:
#   - reports/<id>.html: the report for that dataset
#   - plots/<id>/: all plots as PNGs
#   - results/<id>/: estimates, distances, and Sanity files
#
# Estimates already saved in results/<id>/estimates.RDS are reused, so only
# missing estimators are computed. Use --rerun to recompute everything.
#
# From the terminal (in the project folder):
#   Rscript run_all.R                  # all datasets
#   Rscript run_all.R zeisel hj_ss3    # only these datasets
#   Rscript run_all.R --rerun zeisel   # recompute all estimates for zeisel
#
# Or from R:
#   source("run_all.R")                # all datasets
#   render_dataset("zeisel")           # one dataset
# =====================================================================

# Set project path
project_path <- "/Users/juliaelrod/Desktop/cmu/research/methods/sc_normalization"

# Source custom functions and the list of datasets
source(paste0(project_path, "/sc_normalization_functions.R"))
source(paste0(project_path, "/datasets.R"))

# Increase memory max
mem.maxVSize(2000000)

# Which datasets to run, and whether to recompute estimates
args  <- commandArgs(trailingOnly = TRUE)
rerun <- "--rerun" %in% args
ids   <- setdiff(args, "--rerun")
if (!length(ids)) ids <- names(datasets)

# Check ids before starting
unknown <- setdiff(ids, names(datasets))
if (length(unknown)) stop("Unknown dataset id(s): ", paste(unknown, collapse = ", "))

# Run each dataset; one failure doesn't stop the others
status <- sapply(ids, function(id) {
  tryCatch({
    render_dataset(id, rerun = rerun)
    "done"
  }, error = function(e) {
    message("FAILED (", id, "): ", conditionMessage(e))
    paste("FAILED:", conditionMessage(e))
  })
})

# Summary
message("\nSummary:")
for (id in ids) message("  ", id, ": ", status[[id]])
