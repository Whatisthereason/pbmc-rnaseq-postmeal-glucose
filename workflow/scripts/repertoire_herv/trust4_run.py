"""TRUST4 (TCR and BCR sequences) on the pilot people.

Input is the trimmed FASTQ, not the STAR BAM: the BAMs hold only reads aligned end to end, one alignment per read,
and no unmapped reads; a read across a V(D)J junction cannot align that way.
TRUST4's own files go to <folder of the output table>/Pxx/; the output table lists
the people whose report was written. A person whose TRUST4 run fails is reported and left out. People are P01..Pnn.
"""
import os
import subprocess
import time

import pandas as pd

from lib.rule import load

rule = load()
paths = pd.read_csv(rule.input.pilot_paths, dtype=str)
if "trimmed_fastq" not in paths.columns:
    raise SystemExit("pilot_paths lacks the column trimmed_fastq")
top = os.path.dirname(rule.output.reports)
order = [0, len(paths) - 1] + list(range(1, len(paths) - 1))      # the first and the last person run first
print(f"pilot people: {len(paths)}", flush=True)

done = []
for i in order:
    row, code = paths.iloc[i], f"P{i + 1:02d}"
    out = f"{top}/{code}"
    report = f"{out}/{code}_report.tsv"
    os.makedirs(out, exist_ok=True)
    if os.path.exists(report):
        os.remove(report)                   # a report left by an earlier run must not pass for this run's
    t0 = time.time()
    with open(f"{out}/trust4.log", "w") as log:
        run = subprocess.run(["run-trust4", "-u", row["trimmed_fastq"], "-f", rule.params.fasta, "--ref", rule.params.imgt,
                              "-t", str(rule.params.threads), "-o", code, "--od", out], stdout=log, stderr=subprocess.STDOUT)
    if run.returncode != 0 or not os.path.exists(report):
        print(f"{code}: TRUST4 FAILED, exit {run.returncode}; see {out}/trust4.log", flush=True)
        continue
    print(f"{code}: done in {(time.time() - t0) / 60:.1f} min", flush=True)
    done.append({"row": i, "person": code, "report": report})

pd.DataFrame(done, columns=["row", "person", "report"]).to_csv(rule.output.reports, index=False)
print(f"TRUST4 reports: {len(done)} of {len(paths)} people")
