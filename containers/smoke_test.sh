#!/bin/bash
# v2 smoke test: tools, Python, R (smoke_test.R), HERV environment, resources.
# Random or bundled test data only. Run offline and as a non-root user:
#   podman run --rm --network none --user 1000:1000 <image> bash /opt/cgm/smoke_test.sh
set -euo pipefail
echo "== tools (main environment)"
samtools --version | head -1
bcftools --version | head -1
plink2 --version
command -v run-trust4 || command -v trust4 || { echo "TRUST4 not found"; exit 1; }
bedtools --version
parallel --version | head -1
vim --version | head -1
nano --version | head -1
R --version | head -1
x86_64-conda-linux-gnu-c++ --version | head -1
command -v liftOver

echo "== notebook kernels"
jupyter kernelspec list

echo "== python"
python - <<'EOF'
import importlib.metadata as md, importlib
mods = {"numpy": "numpy", "pandas": "pandas", "scipy": "scipy", "sklearn": "scikit-learn",
        "statsmodels": "statsmodels", "pyarrow": "pyarrow", "matplotlib": "matplotlib",
        "seaborn": "seaborn", "scanpy": "scanpy", "anndata": "anndata", "leidenalg": "leidenalg",
        "igraph": "igraph", "umap": "umap-learn", "decoupler": "decoupler", "pydeseq2": "pydeseq2",
        "pysam": "pysam", "ipykernel": "ipykernel"}
for m, dist in mods.items():
    importlib.import_module(m)
    try: v = md.version(dist)
    except md.PackageNotFoundError: v = "?"
    print(f"{m:12s} {v}")

import os, json, pathlib
import numpy as np, pandas as pd, decoupler as dc
res = pathlib.Path(os.environ["CGM_RESOURCES"])
for name, info in json.loads((res / "MANIFEST.json").read_text())["files"].items():
    print(f"resource {name}: {info['rows']} rows, {info['n_sources']} sources")
net = pd.read_parquet(res / "progeny_human.parquet")
genes = net["target"].drop_duplicates().to_numpy()[:2000]
rng = np.random.default_rng(0)
mat = pd.DataFrame(rng.normal(size=(20, len(genes))), columns=genes, index=[f"s{i}" for i in range(20)])
out = dc.mt.ulm(data=mat, net=net, verbose=False) if hasattr(dc, "mt") else dc.run_ulm(mat=mat, net=net, verbose=False)
print("decoupler ulm on random data:", out[0].shape)
import scanpy as sc, anndata as ad
a = ad.AnnData(rng.poisson(5, size=(200, 300)).astype("float32"))
sc.pp.log1p(a); sc.pp.pca(a, n_comps=10); sc.pp.neighbors(a)
sc.tl.leiden(a, flavor="igraph", n_iterations=2, directed=False)
print("leiden on random data:", a.obs["leiden"].nunique(), "clusters")
from sklearn.svm import NuSVR
NuSVR(nu=0.5).fit(rng.normal(size=(50, 5)), rng.normal(size=50)); print("NuSVR ok")
EOF

echo "== R"
Rscript /opt/cgm/smoke_test.R

echo "== HERV environment"
herv python --version
herv telescope --version
herv bowtie2 --version | head -1
herv featureCounts -v 2>&1 | grep -i featurecounts | head -1
herv samtools --version | head -1
herv umi_tools --version
herv python - <<'EOF'
import numpy, pysam, telescope
print("herv env: numpy", numpy.__version__, "| pysam", pysam.__version__, "| telescope", telescope.__file__)
EOF
# Telescope end-to-end on its bundled test data, if the package ships it.
if TCMD=$(herv telescope test 2>/dev/null); then
  mkdir -p /tmp/telescope_test && cd /tmp/telescope_test
  echo "test command: $TCMD"
  herv $TCMD --outdir /tmp/telescope_test 2>&1 | tail -3 || { echo "Telescope test run failed"; exit 1; }
  ls /tmp/telescope_test | head
  echo "Telescope test run ok"
else
  echo "WARNING: telescope has no bundled test data; real test = stage 15 pilot"
fi

echo "== GWAS environment"
gwas regenie --version 2>&1 | head -3

echo "== resources"
ls -la "$CGM_RESOURCES" "$CGM_RESOURCES/trust4" "$CGM_RESOURCES/iobr_cache" "$CGM_RESOURCES/herv" "$CGM_RESOURCES/liftover"
( cd "$CGM_RESOURCES/trust4"     && sha256sum -c SHA256SUMS )
( cd "$CGM_RESOURCES/iobr_cache" && sha256sum -c SHA256SUMS )
( cd "$CGM_RESOURCES/herv"       && sha256sum -c SHA256SUMS )
( cd "$CGM_RESOURCES/liftover"   && sha256sum -c SHA256SUMS )
echo "HERV loci: Telescope genes $(awk -F'\t' '$3=="gene"' "$CGM_RESOURCES/herv/transcripts.gtf" | wc -l), ERVmap $(wc -l < "$CGM_RESOURCES/herv/ERVmap.bed") (chrY $(awk -F'\t' '$1=="Y"' "$CGM_RESOURCES/herv/ERVmap.bed" | wc -l))"
echo "SMOKE TEST PASSED"
