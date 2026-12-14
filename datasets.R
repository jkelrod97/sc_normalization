# =====================================================================
# Datasets
#
# One entry per dataset. The name of each entry is the dataset id, which is
# used for its folders: results/<id>/, plots/<id>/, and reports/<id>.html.
#
# Settings for each dataset:
#   - title: shown in the report and on the plots
#   - prep: preparation notebook (in notebooks/prep/) that creates the dataset's
#       observed counts and ground truth and saves them with save_prepared()
#   - excluded: (optional) estimators to skip for this dataset,
#       e.g. c("glmpca_50", "glmpca_100"). Use this for estimators that return
#       exact zeros on this dataset (get_estimates drops them anyway, but they
#       would be refitted on every run)
#
# To add a dataset:
#   1. Write its preparation notebook in notebooks/prep/, ending with
#      save_prepared("<id>", obs = <observed counts>, truth = <true counts>)
#   2. Add an entry below
#   3. Run its preparation notebook, then the analysis (see run_all.R)
# =====================================================================

datasets <- list(

  # A. CTA-seq (Fahrenberger et al. 2025), setting 1
  cta_seq_10x = list(
    title = "CTA-seq data, setting 1 (10x as observed counts)",
    prep  = "A_cta_seq.Rmd"
  ),

  # A. CTA-seq (Fahrenberger et al. 2025), setting 2
  cta_seq_downsampled = list(
    title = "CTA-seq data, setting 2 (downsampled CTA-seq as observed counts)",
    prep  = "A_cta_seq.Rmd"
  ),

  # B. Zeisel et al. (2015), mouse cortex and hippocampus
  zeisel = list(
    title    = "Zeisel 2015 mouse brain cells \n (high-depth cells downsampled to mimic low-depth cells)",
    prep     = "B_zeisel.Rmd",
    excluded = "glmpca_50"   # returns exact zeros
  ),

  # C. Hagemann-Jensen et al. (2020) Smart-seq3, human PBMCs
  hj_ss3 = list(
    title    = "HJ et al. Smartseq-3 data \n (downsampled to match 10x depths)",
    prep     = "C_hj_ss3.Rmd",
    excluded = "glmpca_25"   # returns exact zeros
  ),

  # D. Hahaut et al. (2022) FLASH-seq, retinal organoids
  flash_seq = list(
    title    = "FLASH-seq data, \nHahaut et al. 2022, retinal organoids",
    prep     = "D_flash_seq.Rmd",
    excluded = c("glmpca_50", "glmpca_75")   # return exact zeros
  ),

  # E. Bagnoli et al. (2018) mcSCRB-seq, mouse JM8 embryonic stem cells
  mcscrb = list(
    title    = "mcSCRB-seq data, \nBagnoli et al. 2018, mouse embryonic stem cells (downsampled)",
    prep     = "E_mcSCRB.Rmd",
    excluded = "glmpca_50"   # returns exact zeros
  ),

  # F. SymSim simulated data (Zhang et al. 2019)
  symsim = list(
    title = "SymSim data",
    prep  = "F_symsim.Rmd"
  ),
  
  # G. SymSim simulated data (Zhang et al. 2019)
  symsim_2 = list(
    title = "SymSim data 2",
    prep  = "G_symsim.Rmd"
  )
)
