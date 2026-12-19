# PBMC RNA-seq and post-meal glucose

## What is this project about?
Does the immune-cell composition of blood, estimated from RNA-seq of peripheral blood mononuclear cells, improve a
model of the glucose curve after dinner? Data: Human Phenotype Project (HPP); course project CBIO7102, MBZUAI.

## Is there a publication?
Not yet. The preprocessing of the glucose curves follows Lutsker et al., "A foundation model for continuous glucose monitoring data", Nature (2026), doi:10.1038/s41586-025-09925-9; it is done by the
co-author's unpublished code and enters this pipeline only as input tables (see Data).

## What is in this repository?
Each rule is one script with declared inputs, outputs and parameters. `workflow/run.py` builds the dependency graph
from these declarations and runs what is out of date (the Snakemake idea, without Snakemake).

    config/config.yaml       paths, container images, thresholds, seeds
    workflow/pipeline.yaml   rule files in run order
    workflow/rules/          rules, one file per module
    workflow/scripts/        one script per rule (Python or R)
    workflow/lib/            shared functions
    containers/              recipe of the analysis image (see containers/README.md)
    metadata/                data sources and fields read (see metadata/README.md)
    docs/                    structure.md, decisions.md
    tests/                   runner tests on a toy pipeline; publication check

## Modules
1. `ingest`: samples, read counts, genetic sex, blood counts, body measurements.
2. `qc`: library quality, sex checks, gene detectability.
3. `expression`: normalisation, PCA, sample exclusion, batch check.
4. `deconvolution`: cell fractions by ABIS, IOBR and corrected xCell; later modules use IOBR's CIBERSORT with LM22.
5. `deconvolution_validation`: estimates against measured blood counts, age, sex, BMI and library chemistry.
6. `repertoire_herv`: immune-receptor repertoire (TRUST4) in a pilot group.
7. `cgm_phenotype`: person-level traits of post-dinner glucose curves and whole CGM records.
8. `prediction`: functional mixed models of the curve, cross-validated over people: baseline M0; M0 plus the
   monocyte-to-lymphocyte ratio; M0 plus the CD4 memory share of lymphocytes.
9. `coexpression`: WGCNA gene modules; do their eigengenes improve M0.
10. `tf_activity`: transcription-factor activity (DoRothEA regulon, VIPER); do its principal components improve M0.
11. `figures`.

## What hardware does it need?
Measured in the HPP research environment (4 cores, 15.8 GB RAM): loading, quality control and expression
(20 rules) took 10 minutes. The resampling check of the gene-module networks takes more than 2 h 39 min. The analysis image
needs about 6.3 GB of disk (measured before the mixed-model and regulon packages were added).

## How do I reproduce the analyses?
The data are available only inside the HPP research environment, so the pipeline runs only there.
- In `config/config.yaml`, set the values marked `SET THIS`: data root, Python of the HPP environment, the analysis image.
- Inputs not made by the pipeline, under the data root: CGM series `hpp_datasets/cgm` and five tables of the
  co-author's CGM preprocessing, `rna-seq/paper_method/highest_calory_windows/dinner/03_paper_dinner_{curves,meals,items}.parquet`
  and `rna-seq/results/{cgm_filtered,clinical_variables_expanded_yearly0_filtered}.parquet`. Without them
  `cgm_phenotype`, `prediction` and every rule that uses their outputs stop.
- The LM22 signature file is not included: obtain it from the CIBERSORT authors and place it at
  `deconvolution.lm22_path` (the pipeline reads only its header, the 22 cell-type names).
- `coexpression.freeze`: two module lists chosen by hand from the module review; until set, the freeze rule and
  the coexpression rules after it stop.

### Run
    python workflow/run.py --dry-run       # what would run, and why
    python workflow/run.py [RULE ...]      # everything out of date, or only these rules and their inputs
    python workflow/run.py --force RULE    # rerun although up to date

`run.ipynb` does the same from a notebook. Outputs and logs go to `paths.results`. A rule reruns when an output is
missing, its declaration changed, its script or an input is newer than its outputs, or a rule upstream reran;
`workflow/lib/` is not tracked.

## Software
Each rule names an environment from `config.envs`: `pheno` (Python with the HPP library `pheno_utils`, loading),
`analysis` (one container image, built from `containers/`: Python 3.12, R 4.4, IOBR, TRUST4, WGCNA, lme4 and
fastFMM, DoRothEA and VIPER, GO.db). Software versions are pinned in `containers/pixi.lock`.

## Tests
    python -I tests/workflow/test_run.py

The R check needs `Rscript` on the PATH or in `RSCRIPT`.

    python -I tests/check_public.py         # run before every commit: nothing private in the repository

Project-specific patterns for this check can be kept in a file outside the repository: `PUBLIC_CHECK_LOCAL=<file>`.

## What outputs should I expect?
Tables and figures under `paths.results`, one folder per module, as declared in `workflow/rules/*.yaml`.

## Data
See `metadata/README.md`. HPP data are not public; access is granted by the Human Phenotype Project on application
(dataset documentation: https://knowledgebase.pheno.ai). No participant-level data are in this repository.

## License
Code: MIT (see `LICENSE`). The LM22 signature matrix and the HPP data are not covered and not included.

## Authors and contact
Aleksandr Efremov (GitHub: Whatisthereason, ORCID 0000-0001-7016-5108) and Cristina Correa Segade
(GitHub: CrisCorreaS, ORCID 0009-0006-5667-9296). Questions and problems: open an issue in this repository.

## Cite
See `CITATION.cff` (GitHub: "Cite this repository").
