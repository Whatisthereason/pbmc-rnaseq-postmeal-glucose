# Analysis decisions

Decisions that shape the results, with the date they were taken. Thresholds and their reasons are also in
`config/config.yaml`.

## Samples and expression
- 2026-10-21: keep a gene if at least 20 % of people have at least 10 counts (fixed before the data were seen).
- 2026-11-16: sequencing groups listed in `expression.excluded_groups` are excluded after the sample-identity check.
- 2026-11-16: samples with clear expression of both XIST and the Y-chromosome genes are excluded as possible mixtures.
- 2026-12-17: the spike-in filter also removes the human genes ERCC1-8; kept as in the runs that produced the results.
- Library chemistry: Nextera before batch 20230524, TDE1 from it on (`ingest.tde1_first_batch` in `config/config.yaml`).

## Cell-type deconvolution
- 2026-12-17: cell fractions come from the CIBERSORT implementation of the IOBR package with the LM22 signature.
  Our own re-implementation was removed, as were the tumour-oriented methods TIMER, ESTIMATE and IPS
  (not meaningful for healthy blood).
- 2026-12-16: xCell was recomputed with a corrected first step; only its monocyte estimate agrees with CIBERSORT,
  so it is reported as a check, not used downstream.

## Glucose phenotype and prediction
- Dinner = the highest-energy meal between 17:30 and 23:00, curves at 0-180 min every 15 min (co-author's
  preprocessing). Only complete and clean curves are used.
- Cohort of the prediction models: 1,797 people, 9,833 dinners.
- Whole-record CGM features: 1,706 of 1,793 people (87 records have fewer than 500 glucose values).
- Baseline model: age, sex, BMI, pre-dinner glucose, carbohydrate, fat, protein, fibre, sequencing batch;
  random intercept per person; the curve as a functional outcome.
- Added in turn to the baseline: log ratio of monocytes to lymphocytes; share of CD4 memory T cells among lymphocytes.
- Cross-validation: 5 folds of whole people, stratified by batch and sex; metric = out-of-fold R2 with equal weight
  per person; 95 % intervals from 1,000 bootstrap resamples of people. Seeds in `config/config.yaml`.
- Reproducibility criterion: the same numbers to the printed precision, not identical files.

## Removed from the pipeline (2026-12-17)
Gene-level association scans, endogenous-retrovirus pilots, clustering of the glucose traits and several
exploratory checks. They did not enter the reported results.
