# Containers

The analysis runs inside the HPP research environment, which has no internet access. All software therefore
comes in container images that are built outside and loaded there. Rules name their image through `config.envs`
in `config/config.yaml`.

## Analysis image (`analysis` in `config.envs`)

Built from this folder. The software is defined by `pixi.toml` and pinned exactly by `pixi.lock`; the
`Containerfile` installs it with `pixi install --locked`, so the image and the lock file cannot drift apart.
Everything the image needs at run time (CRAN source packages, IOBR reference data, annotation files) is
downloaded during the build and checked against the sha256 sums in `pins/`.

| File | Purpose |
|---|---|
| `Containerfile` | three stages: pixi, build (locked environments, CRAN packages, resources), slim final image on `ubuntu:24.04` |
| `pixi.toml`, `pixi.lock` | software of the three environments, linux-64 |
| `pins/*.sha256` | checksums of everything downloaded outside conda |
| `fetch_resources.py` | downloads and verifies the pinned resources during the build |
| `entrypoint.sh`, `herv.sh`, `gwas.sh` | activate the main environment, or the `herv` / `gwas` environment for one command |
| `smoke_test.sh`, `smoke_test.R` | offline check of the finished image |
| `build.sh` | build, smoke test, export (Podman) |

Environments in the image:

| Environment | Contents | Call |
|---|---|---|
| main | Python 3.12, R 4.4, IOBR, WGCNA, limma, lme4, fastFMM, VIPER, DoRothEA, GO.db, TRUST4, samtools | directly |
| `herv` | Python 3.10, Telescope 1.0.3, bowtie2, featureCounts | `herv <command>` |
| `gwas` | regenie | `gwas <command>` |

The `herv` and `gwas` environments are not used by the current pipeline; they are kept so that the recipe
matches the image the results were produced with.

Build (needs Podman, internet, about 16 GB free disk):

    bash build.sh

The smoke test must end with `SMOKE TEST PASSED`. Known flaw: it can stop with exit code 141 (a `| head -1`
under `set -o pipefail`); run it again.

Results in the course report: modules up to the deconvolution checks ran in `cgm-pbmc:20261119`
(image ID `sha256:d3e70e7b7cf70bbce42a343f2bbd383ece5acc9005d0c436adec35471e53dac8`); the mixed-model, prediction,
gene-module and regulon rules ran in the co-author's R 4.4 images. This recipe merges both into one image
(lme4 2.0-6 here); it has not yet been built and re-run, so small numerical differences are possible.

## Changing the software

1. Edit `pixi.toml` (conda packages) or `pins/cran.sha256` (R packages built from CRAN source).
2. `bash relock.sh`: the only step that rewrites `pixi.lock`.
3. `bash update_pins.sh`: fills in the sha256 of new CRAN tarballs (lines marked `PIN_ME`).
4. `bash build.sh` with a new `TAG`; commit `pixi.toml`, `pixi.lock` and `pins/` together.
