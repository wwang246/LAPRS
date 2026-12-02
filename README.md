# LAPRS: Latent Annotation-guided Polygenic Risk Scores

A repository for fitting and evaluating LAPRS, a hierarchical Bayesian polygenic risk score method that models latent cis- and trans-regulatory genetic effects for protein traits.

## Overview
LAPRS models genetic effects using a latent mixture of cis- and trans-associated components informed by genomic distance from the protein-coding gene. Variant-level posterior inclusion probabilities and cis/trans assignment probabilities are estimated jointly with effect sizes through variational inference, while global sparsity, component-specific effect variances, local shrinkage, and residual variance are learned from the data.

The repository contains code for simulation studies, genome-wide real-data analyses of protein traits, comparison with existing polygenic prediction methods, posterior architecture summaries, and manuscript figures. A full-matrix LAPRS implementation is provided for simulations and moderate-dimensional analyses, together with a blockwise implementation for scalable genome-wide fitting.

The main analyses include:
- LAPRS prediction performance across simulation settings
- Recovery of latent cis/trans genetic architecture
- Sensitivity to heritability, dimensionality, LD structure, sample size, polygenicity, and prior parameters
- Genome-wide prediction of seven protein traits
- Comparison with SBayesR, PRS-CS, lassosum2, LDpred2, and VIPRS
- Posterior inclusion probability and local-signal analyses

## Package and software requirements
All primary analyses were run within <a href="https://www.r-project.org">R</a> version 4.5.0. An Intel MKL-enabled R installation was used for computationally intensive analyses.

R packages:
- Matrix (version 1.7.6)
- matrixStats (version 1.5.0)
- bigsnpr (version 1.12.21)
- bigstatsr (version 1.6.2)
- bigsparser (version 0.7.3)
- data.table (version 1.18.6.1)
- dplyr (version 1.2.1)
- genio (version 1.1.2)
- ggplot2 (version 4.0.3)
- hdf5r (version 1.3.12)
- reticulate (version 1.46.0)

External software and comparison-method implementations:
- GCTB / SBayesR (version 2.5.5)
- PRS-CS (v1.1.0-11-g5330390; Git commit `53303906784c3360b9a1a7fa000b32c73eda9d5a`), run with Python 3.11.15. Minor local NumPy scalar-conversion compatibility edits were applied to `gigrnd.py` and `mcmc_gtb.py`.
- VIPRS (version 0.1.4)
- magenpy (version 0.2.1)
- PLINK 2 (v2.0.0-a.6.13LM, 15 May 2025)
- Apptainer (version 1.5.0-1.el8)

To install a specific R package version,
```r
install.packages("remotes")
remotes::install_version("bigsnpr", version = "1.12.21")
```

## Repository structure

```text
LAPRS/
├── LAPRS/                         # Core LAPRS implementation
├── plots/                         # Manuscript and diagnostic figures
├── real_data_analysis/            # Real-data fitting and comparison methods
│   └── shell_scripts/             # Cluster shell scripts
├── simulations/                   # Simulation generation and benchmarking
│   └── run_simulations_longleaf.sh # Longleaf simulation launcher
├── LICENSE
└── README.md
```

### 1. Core LAPRS implementation — `LAPRS/`
The `LAPRS/` directory contains the main LAPRS fitting code.

- `LAPRS.R`: full-matrix implementation of LAPRS. The genotype matrix and phenotype are standardized, the full LD matrix is constructed, and coordinate-ascent variational inference is performed jointly across variants. This implementation is intended primarily for simulations and moderate-dimensional settings where the full p x p LD matrix is computationally feasible.
- `LAPRS_blockwise.R`: scalable genome-wide implementation. LD is represented using genomic blocks rather than one full genome-wide matrix, while an exact global residual is maintained across blocks so that each block update accounts for the current contribution of variants elsewhere in the genome.
- Supporting block-preparation and initialization functions are used by the genome-wide implementation to calculate and reuse block-level LD, summary statistics, and genotype-standardization quantities.

### 2. Simulations — `simulations/`
The `simulations/` directory contains the simulation framework and comparison-method benchmarking code.

- `simulate_pqtl_data_ldblocks.R`: generates simulated genotype and protein-trait data with cis/trans genetic architecture and LD-block structure.
- `methods_compare_helper_functions.R`: implements summary-statistic preparation and the simulation comparison methods SBayesR, PRS-CS, lassosum2, LDpred2, and VIPRS, together with platform-specific software/path configuration.
- `methods_compare_implement_run.R`: defines the six simulation scenarios, sources the core LAPRS and simulation functions, runs the benchmarking workflow, and writes simulation metadata and diagnostics.
- `run_simulations_longleaf.sh`: Longleaf SLURM launcher for the simulation workflow. It sets the R library, platform, and repository-root environment variables before running `methods_compare_implement_run.R`.

The simulation experiments vary:
- number of variants
- heritability
- LD decay
- sample size
- cis/trans polygenicity and effect-size architecture
- LAPRS prior parameters

Simulation comparison methods include SBayesR, PRS-CS, lassosum2, LDpred2, and VIPRS. Simulation-matched LD information is used rather than the external LD references used for the real-data analyses.


The simulation scripts support both Longleaf and local execution through two environment variables:

- `LAPRS_PLATFORM`: accepted values are `"longleaf"`, `"local"`, or `"auto"`. `"auto"` detects Longleaf from the host name and otherwise uses the local configuration.
- `LAPRS_SOURCE_DIR`: path to the root of the LAPRS repository, i.e. the directory containing `LAPRS/`, `simulations/`, `plots/`, and `real_data_analysis/`.

For Longleaf, these are set in `simulations/run_simulations_longleaf.sh`:

```bash
export LAPRS_PLATFORM=longleaf
export LAPRS_SOURCE_DIR=/path/to/LAPRS
```

The simulation runner can then be submitted as:

```bash
sbatch simulations/run_simulations_longleaf.sh simulations/methods_compare_implement_run.R
```

### 3. Real-data analysis — `real_data_analysis/`
The `real_data_analysis/` directory contains the genome-wide protein analyses and the final comparison-method pipeline.

- `LAPRS_real_data_analysis.R`: prepares HM3 variants and LD blocks, obtains protein-gene annotations, fits genome-wide blockwise LAPRS, and generates protein-specific LAPRS results.
- `summary_stat_prepare.R`: residualizes protein outcomes for the covariate-adjusted analyses, writes PLINK phenotype files, and converts PLINK2 GWAS output to the common canonical summary-statistic format.
- `comparison_methods.R`: shared implementation of the final real-data comparison methods, including SBayesR, PRS-CS, lassosum2, LDpred2, and VIPRS.
- `comparison_results_analyze_adjusted.R`: evaluates comparison methods using covariate-adjusted protein outcomes. Grid-based methods are selected by five-fold cross-fitting within the independent evaluation cohort.
- `comparison_results_analyze_unadjusted.R`: analogous sensitivity analysis using unadjusted observed protein outcomes.
- `convert_eur_ld_to_sfbm.R`: converts the downloaded European HapMap3 LD reference into the SFBM correlation object and matching variant map used by LDpred2 and lassosum2.
- `run_sbayesr.R`, `run_prscs.R`, `run_lassosum2.R`, `run_ldpred2.R`, and `run_viprs.R`: protein-specific array-job wrappers for fitting each comparison method.

The final real-data analyses include seven proteins:
`GDF15`, `IL6R`, `PCSK9`, `SHBG`, `ANGPTL3`, `APOE`, and `CCL4`.

For covariate-adjusted analyses, protein outcomes are residualized using age, sex, ten genetic principal components, and assay batch before model fitting and evaluation.

### 4. Cluster scripts — `real_data_analysis/shell_scripts/`
Shell scripts used to run the real-data pipeline are stored under `real_data_analysis/shell_scripts/`.

```text
real_data_analysis/shell_scripts/
├── run_gwas.sh
├── sbayesr_real.sh
├── prscs_real.sh
├── lassosum2_real.sh
├── ldpred2_real.sh
├── viprs_LD.sh
└── viprs_real.sh
```

- `run_gwas.sh`: runs the protein-specific training GWAS used to construct the canonical summary statistics.
- `sbayesr_real.sh`, `prscs_real.sh`, `lassosum2_real.sh`, `ldpred2_real.sh`, and `viprs_real.sh`: submit the corresponding real-data comparison methods.
- `viprs_LD.sh`: computes the chromosome-level VIPRS/magenpy LD stores from the training genotypes.

In the final real-data analyses, SBayesR, PRS-CS, lassosum2, and LDpred2 use external European-ancestry LD references, whereas VIPRS uses LD calculated directly from the training genotypes.

### 5. Figures — `plots/`
Code for manuscript and diagnostic figures is located in `plots/`.

```text
plots/
├── LAPRS_identifiable_plots.R
├── LAPRS_plots_misc.R
├── LAPRS_r_squared_plots.R
├── motivating_figure_LAPRS.R
└── motivating_figure_mult_LAPRS.R
```

- `LAPRS_r_squared_plots.R`: simulation prediction-performance plots across the main parameter settings.
- `LAPRS_identifiable_plots.R`: posterior recovery plots for active-variant and latent cis/trans assignment probabilities.
- `LAPRS_plots_misc.R`: runtime, LD-block-size, and additional real-data architecture figures.
- `motivating_figure_LAPRS.R`: detailed LAPRS motivating example for IL6R.
- `motivating_figure_mult_LAPRS.R`: genome-wide and local posterior architecture plots across the seven analyzed proteins.

## Real-data LD references
The final comparison methods use the following LD resources:

- **SBayesR:** precomputed UK Biobank European HapMap3 eigen LD reference distributed for GCTB.
- **PRS-CS:** precomputed UK Biobank European LD blocks (`ldblk_ukbb_eur`).
- **LDpred2 / lassosum2:** precomputed European HapMap3 LD matrices converted to a genome-wide SFBM using `real_data_analysis/convert_eur_ld_to_sfbm.R`.
- **VIPRS:** chromosome-level LD stores computed directly from the training genotypes using magenpy.

## Reproducibility
The analyses were run using R 4.5.0 with the package versions listed above. Longleaf simulation jobs additionally load the required cluster modules, including Intel and Apptainer, through `simulations/run_simulations_longleaf.sh`.

For analyses, the user R library was set through:

```bash
export R_LIBS_USER=/path/to/project/R_packages/R-4.5.0-MKL
```

The R executable used for the primary analyses was:

```bash
/home/user/R-4.5.0/bin/R
```

The corresponding library search order was:

```text
/path/to/project/R_packages/R-4.5.0-MKL
/home/user/R-4.5.0/library
```

Most analysis packages were loaded from the user library above; Matrix 1.7.6 was loaded from the R 4.5.0 installation library.

Package versions and library locations can be verified within R using:

```r
sessionInfo()
.libPaths()
packageVersion("bigsnpr")
find.package("bigsnpr")
```

For PRS-CS, the implementation used the repository state identified by Git commit `53303906784c3360b9a1a7fa000b32c73eda9d5a` (`v1.1.0-11-g5330390`). The local edits to `gigrnd.py` and `mcmc_gtb.py` only convert NumPy scalar objects to standard Python scalars for compatibility with the analysis environment and do not alter the PRS-CS statistical model.
