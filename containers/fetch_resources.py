"""Fetch public prior-knowledge resources at BUILD time and save them as parquet.

The TRE may have no internet, so the analysis code must read these files
from $CGM_RESOURCES instead of downloading them at run time.
The script fails loudly if any resource cannot be fetched.

Usage: python fetch_resources.py /opt/cgm/resources
"""
import datetime
import hashlib
import inspect
import json
import pathlib
import sys
import time

import decoupler as dc

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
print("decoupler version:", dc.__version__)
ATTEMPTS, WAIT_S = 4, 30


def fetch(name, **kwargs):
    """decoupler 2.x has dc.op.<name>(); 1.x had dc.get_<name>()."""
    if hasattr(dc, "op") and hasattr(dc.op, name):
        fn = getattr(dc.op, name)
    else:
        fn = getattr(dc, f"get_{name}")
    print(f"{name}: {fn.__module__}.{fn.__name__}{inspect.signature(fn)}")
    # Retry: a short network/DNS drop on the build machine broke one v2 build
    # (2026-11-19, 'Temporary failure in name resolution' for zenodo.org).
    for attempt in range(1, ATTEMPTS + 1):
        try:
            return fn(**kwargs)
        except Exception as err:
            if attempt == ATTEMPTS:
                raise
            print(f"  attempt {attempt}/{ATTEMPTS} failed ({type(err).__name__}); retrying in {WAIT_S} s")
            time.sleep(WAIT_S)


resources = {
    # Full PROGENy model (all genes); filter to the top genes per pathway in the analysis.
    "progeny_human": dict(name="progeny", kwargs=dict(organism="human"), required=True),
    "collectri_human": dict(name="collectri", kwargs=dict(organism="human"), required=True),
    # Optional: an older regulon set, kept only for comparison with CollecTRI.
    "dorothea_human_ABC": dict(name="dorothea", kwargs=dict(organism="human", levels=["A", "B", "C"]), required=False),
}

manifest = {
    "fetched_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    "decoupler_version": dc.__version__,
    "files": {},
    "skipped_optional": {},
}
for label, spec in resources.items():
    try:
        df = fetch(spec["name"], **spec["kwargs"])
    except Exception as err:
        if spec["required"]:
            raise
        manifest["skipped_optional"][label] = repr(err)[:300]
        print(f"WARNING: optional resource {label} skipped: {err!r}")
        continue
    path = out / f"{label}.parquet"
    df.to_parquet(path, index=False)
    info = {
        "rows": int(len(df)),
        "columns": [str(c) for c in df.columns],
        "n_sources": int(df["source"].nunique()) if "source" in df.columns else None,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }
    manifest["files"][path.name] = info
    print(f"saved {path.name}: {info['rows']} rows, {info['n_sources']} sources")

(out / "MANIFEST.json").write_text(json.dumps(manifest, indent=2))
print("manifest written:", out / "MANIFEST.json")
