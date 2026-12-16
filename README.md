Code to accompany "Benchmarking scRNA-seq normalization methods for accurate gene expression proportion recovery" (Elrod & Townes, 2026)

## File structure

```
sc_normalization/
├── sc_normalization_functions.R   Custom R functions: estimators, distances, plotting, and the dataset pipeline
├── datasets.R                     List of datasets and their settings (one entry per dataset id)
├── run_all.R                      Runs the analysis for every dataset (or just some)
├── experiments/                   Simulated data, and follow-up experiments that reuse the prepared datasets
│   ├── symsim_grid.R              Simulated (SymSim) datasets over a grid of simulation settings
│   └── n_cells.R                  Does the number of cells decide whether SAVER or bayNorm wins?
└── notebooks/
    ├── 0_writeup.Rmd              Summary of the whole analysis
    ├── analysis.Rmd               The analysis, run once per dataset
    └── prep/                      One preparation notebook per dataset
        ├── A_cta_seq.Rmd          CTA-seq (Fahrenberger et al. 2025): ids cta_seq_10x and cta_seq_downsampled
        ├── B_zeisel.Rmd           Zeisel et al. (2015) mouse cortex and hippocampus: id zeisel
        ├── C_hj_ss3.Rmd           Hagemann-Jensen et al. (2020) Smart-seq3 PBMCs: id hj_ss3
        ├── D_flash_seq.Rmd        Hahaut et al. (2022) FLASH-seq retinal organoids: id flash_seq
        └── E_mcSCRB.Rmd           Bagnoli et al. (2018) mcSCRB-seq mouse embryonic stem cells: id mcscrb
```

These folders are created locally when the analysis runs, and are not tracked in this repository:

```
├── data/<dataset>/        Original data (orig_data/) and intermediate files from preparation (prep_files/)
├── results/<id>/          Prepared data, estimates, distances, and Sanity files for each dataset
├── plots/<id>/            Plots for each dataset (*_pared.png use the reduced set of estimators)
├── reports/<id>.html      The analysis report for each dataset
├── results/experiments/<name>/   Results of each experiment
└── plots/experiments/<name>/     Plots of each experiment
```

Old files are kept in `_archive` folders.

## How the analysis is organized

Each dataset goes through two steps:

1. **Preparation** (`notebooks/prep/`): one notebook per dataset loads the data, does QC, and builds the "true" and "observed" counts (for example, by down-sampling deeply sequenced cells). It ends with `save_prepared()`, which saves them to `results/<id>/prepared.RDS`.
2. **Analysis** (`notebooks/analysis.Rmd`): the same notebook runs on every dataset. It computes every estimator, the distances to the ground truth, and the plots, and produces one report per dataset.

Each dataset has an id (listed in `datasets.R`), which names its folders in `results/`, `plots/`, and `reports/`.

## Running the analysis

Run each dataset's preparation notebook first. Then, from the project folder:

```
Rscript run_all.R                  # all datasets
Rscript run_all.R zeisel hj_ss3    # only these datasets
Rscript run_all.R --rerun zeisel   # recompute all estimates for zeisel
```

or, from R, `render_dataset("zeisel")`. Estimates already saved for a dataset are reused, so only missing estimators are computed unless `--rerun` (or `rerun = TRUE`) is given.

## Adding a dataset

1. Write a preparation notebook in `notebooks/prep/` that ends with `save_prepared("<id>", obs = <observed counts>, truth = <true counts>)`
2. Add an entry for `<id>` to `datasets.R`
3. Run the preparation notebook, then `Rscript run_all.R <id>`

## Experiments

Each experiment in `experiments/` is a script that saves its results to `results/experiments/<name>/` and its plots to `plots/experiments/<name>/`.

- `symsim_grid.R`: simulates 36 datasets with SymSim, covering three levels of cell-to-cell variation, three numbers of cells (20, 85, and 200), and four capture efficiencies (0.3%, 3%, 6%, and 10%), and runs every estimator that does not rely on GLM-PCA or NewWave. It simulates its own data, so nothing needs to be run first. Summarized in the write-up.

```
Rscript experiments/symsim_grid.R           # run missing datasets, then plot
Rscript experiments/symsim_grid.R --rerun   # simulate and recompute everything
```

- `baynorm_capture.R`: reruns bayNorm on every SymSim grid dataset with the true capture efficiency (the setting, and each cell's observed proportion of its true transcripts) instead of the default 6%, to see whether the assumed capture efficiency matters. It reuses the grid's data and distances, so `symsim_grid.R` must be run first. Not included in the current write-up.

```
Rscript experiments/baynorm_capture.R           # run missing datasets, then plot
Rscript experiments/baynorm_capture.R --rerun   # recompute everything
```

- `n_cells.R`: reruns bayNorm and SAVER on one random sample each of 15, 30, and 60 cells from each dataset with at least 97 cells, to see whether the number of cells decides whether SAVER or bayNorm is better. It reuses the prepared datasets (`results/<id>/prepared.RDS`), so the preparation notebooks and `symsim_grid.R` must be run first. Not included in the current write-up.

```
Rscript experiments/n_cells.R                 # all datasets
Rscript experiments/n_cells.R zeisel mcscrb   # only these datasets
Rscript experiments/n_cells.R --rerun         # recompute all samples
```

Samples already saved are reused unless `--rerun` is given.
