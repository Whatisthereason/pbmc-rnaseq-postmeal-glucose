# Data sources

All data come from the Human Phenotype Project (HPP) and are available only inside its research environment,
on application to the HPP. No data, participant identifiers or derived per-person tables are in this repository.
Dataset documentation: https://knowledgebase.pheno.ai

## HPP datasets read by the pipeline

| Dataset | Read by | What is used |
|---|---|---|
| `rna_seq` | rules of module `ingest` | sample keys, sequencing batch and pool, read counts per gene, alignment statistics, collection time, age and sex; paths of aligned reads for the pilot group of the repertoire analysis |
| `human_genetics` (014) | `ingest_genetics` | DNA-based sex: `genetic_sex`, `chr_x_proportion`, `chr_y_proportion`, `sample_qc_gender_match_check` |
| `blood_tests` (016) | `ingest_blood_tests` | white-cell count and lymphocyte, monocyte, neutrophil and platelet counts (field names in `config/config.yaml`, `ingest.cbc_fields`) |
| `anthropometrics` | `ingest_anthropometrics` | `bmi`, `waist_circumference` |
| `cgm` (time series) | `cgm_phenotype` | glucose readings of each continuous-glucose-monitoring record |

A sequenced sample is identified by `participant_id`, `cohort`, `research_stage`, `array_index`.

## Tables of the co-author's glucose preprocessing

Made by separate, unpublished code that follows Lutsker et al., "A foundation model for continuous glucose monitoring data", Nature (2026), doi:10.1038/s41586-025-09925-9; the pipeline only reads them.

| Table | Content |
|---|---|
| `03_paper_dinner_curves.parquet` | one row per dinner: glucose every 15 min from 15 min before to 180 min after the dinner, completeness and contamination flags |
| `03_paper_dinner_meals.parquet` | one row per dinner: energy, macronutrients, timing |
| `03_paper_dinner_items.parquet` | one row per food item of a dinner: weight and nutrients |
| `cgm_filtered.parquet` | one CGM record per person after quality filtering |
| `clinical_variables_expanded_yearly0_filtered.parquet` | age, sex, BMI, HbA1c history and glycaemic status |

## Resource not redistributed

LM22 immune-cell signature matrix (CIBERSORT): obtain it from its authors; path in `deconvolution.lm22_path`.
