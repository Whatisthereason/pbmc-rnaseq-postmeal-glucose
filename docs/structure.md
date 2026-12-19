# Repository structure

    config/config.yaml        every path, image, threshold, seed and gene list, with the reason for each
    workflow/run.py           the runner: builds the dependency graph from the rule files and runs what is out of date
    workflow/pipeline.yaml    rule files in run order
    workflow/rules/*.yaml     the rules, one file per module; each rule = script + inputs + outputs + parameters + environment
    workflow/scripts/<module>/  one script per rule (Python or R)
    workflow/lib/             functions shared by several scripts (reading the rule file, WGCNA settings, prediction helpers)
    containers/               recipe of the analysis image (pixi environment inside a container)
    metadata/                 which data the pipeline reads and where they come from
    tests/workflow/           tests of the runner on a toy pipeline
    tests/check_public.py     check that nothing private is in the repository (run before each commit)
    run.ipynb                 starts the runner from a notebook in the research environment
    docs/                     this file and the record of analysis decisions

## Data flow

HPP datasets and the co-author's glucose tables (outside the repository) -> `ingest` -> `qc` -> `expression`
-> `deconvolution` -> `deconvolution_validation`; glucose tables -> `cgm_phenotype`;
`cgm_phenotype` + cell fractions -> `prediction`; expression -> `coexpression`, `tf_activity` -> their own
prediction rules; `figures`. All outputs go to `paths.results`, which lies inside the research environment.
