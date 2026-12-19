"""Tests of workflow/run.py on the toy pipeline in tests/workflow/toy/, each check in a fresh temporary copy.

    python -I tests/workflow/test_run.py        (from the repository root)

The copy holds run.py, lib/ and the toy rules; {interpreter} of the toy env `local` finds `python` and `Rscript`
through a bin/ folder put first on PATH, pointing to this interpreter and to the local R.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import yaml

SUBMISSION = Path(__file__).resolve().parents[2]
TOY = Path(__file__).resolve().parent / "toy"
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript") or "Rscript"  # set RSCRIPT to choose one


def make_tree(tmp):
    wf = tmp / "submission" / "workflow"
    shutil.copytree(SUBMISSION / "workflow" / "lib", wf / "lib")
    shutil.copy(SUBMISSION / "workflow" / "run.py", wf)
    for name in ("rules", "scripts"):
        shutil.copytree(TOY / name, wf / name)
    shutil.copy(TOY / "pipeline.yaml", wf)
    shutil.copytree(TOY / "external", tmp / "external")
    config = yaml.safe_load((TOY / "config.yaml").read_text())
    config["paths"]["base"] = str(tmp)
    write_config(tmp / "submission" / "config" / "config.yaml", config)
    (tmp / "studies" / "data").mkdir(parents=True)
    (tmp / "studies" / "data" / "raw.txt").write_text("5")
    (tmp / "bin").mkdir()
    for name, target in (("python", sys.executable), ("Rscript", RSCRIPT)):
        (tmp / "bin" / name).write_text(f'#!/bin/sh\nexec "{target}" "$@"\n')
        (tmp / "bin" / name).chmod(0o755)


def write_config(path, config):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(config, sort_keys=False))


def read_config(tmp):
    return yaml.safe_load((tmp / "submission" / "config" / "config.yaml").read_text())


def results(tmp):
    return f"{tmp}/studies/rna-seq/results"  # written by hand, not by the resolver under test


def expected(tmp, factor=2):
    """The resolved rule JSON of a, b, c, built by hand from the toy config."""
    res, script = results(tmp), f"{tmp}/submission/workflow/scripts/step.py"
    def rule(name, inputs, params):
        return {"name": name, "module": "toy", "env": "local", "script": script, "input": inputs,
                "output": {"out": f"{res}/toy/{name}.txt"}, "params": params, "log": f"{res}/logs/{name}.log"}
    return {"a": rule("a", {"raw": f"{tmp}/studies/data/raw.txt"}, {}),
            "b": rule("b", {"a": f"{res}/toy/a.txt"}, {"factor": factor, "opts": {"k": 3}}),
            "c": rule("c", {"b": f"{res}/toy/b.txt"}, {})}


def run(tmp, *args, expect=None, **env):
    """Run run.py in the copy; returns exit code, all output, and the rules it ran (or would run) in order."""
    env = {**os.environ, "PATH": f"{tmp}/bin:{os.environ['PATH']}", "TOY_RESULTS": results(tmp),
           "TOY_EXPECT": json.dumps(expect or expected(tmp)), **env}
    p = subprocess.run([sys.executable, "-I", str(tmp / "submission/workflow/run.py"), *args],
                       capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr, re.findall(r"^rule (\S+) \(", p.stdout, re.M)


def ok(tmp, *args, **kw):
    code, out, ran = run(tmp, *args, **kw)
    assert code == 0, out
    return ran


def add_rules(tmp, rules):
    path = tmp / "submission/workflow/rules/toy.yaml"
    path.write_text(yaml.safe_dump({"rules": yaml.safe_load(path.read_text())["rules"] + rules}, sort_keys=False))


def touch(path):
    time.sleep(0.05)  # the file system clock is coarse; keep the touch clearly later than the last write
    os.utime(path)


def snapshot(folder):
    return {p: p.stat().st_mtime_ns for p in Path(folder).rglob("*")}


def check1(tmp):
    ran = ok(tmp)
    assert ran == ["a", "b", "c", "d"], ran
    assert Path(results(tmp), "toy/c.txt").read_text() == "10.0"


def check2(tmp):
    ok(tmp)
    code, out, ran = run(tmp)
    assert code == 0 and ran == [] and "nothing to run" in out, out


def check3(tmp):
    ok(tmp)
    touch(Path(results(tmp), "toy/a.txt"))  # input of b and d; c is downstream of b; a is upstream
    ran = ok(tmp)
    assert ran == ["b", "c", "d"], ran


def check4(tmp):
    ok(tmp)
    config = read_config(tmp)
    config["toy"]["factor"] = 3
    write_config(tmp / "other.yaml", config)
    ran = ok(tmp, "--config", str(tmp / "other.yaml"), expect=expected(tmp, factor=3))
    assert ran == ["b", "c"], ran
    assert Path(results(tmp), "toy/c.txt").read_text() == "15.0"


def check5(tmp):
    code, out, ran = run(tmp, TOY_FAIL="b")
    assert code != 0 and ran == ["a", "b"], (ran, out)
    assert "toy failure marker" in out and "exit code 3" in out, out
    assert not Path(results(tmp), "toy/c.txt").exists() and not Path(results(tmp), "logs/c.log").exists()
    assert not Path(results(tmp), "ext/d.txt").exists()
    ran = ok(tmp, "--dry-run")  # b left its output behind before failing; it must still count as not done
    assert ran == ["b", "c", "d"], ran


def check6(tmp):
    code, out, ran = run(tmp, TOY_EMPTY="b")
    assert code != 0 and ran == ["a", "b"], (ran, out)
    assert "rule b failed" in out and "toy/b.txt" in out, out
    assert not Path(results(tmp), "toy/c.txt").exists()


def check7(tmp):
    rule = {"module": "toy", "script": "scripts/step.py", "env": "local"}
    cases = {
        "cycle": ([{**rule, "name": "cyc_one", "input": {"x": "{results}/cyc/two.txt"}, "output": {"y": "{results}/cyc/one.txt"}},
                   {**rule, "name": "cyc_two", "input": {"x": "{results}/cyc/one.txt"}, "output": {"y": "{results}/cyc/two.txt"}}],
                  None, ["cycle", "cyc_one", "cyc_two"]),
        "duplicate output": ([{**rule, "name": "dup_out", "output": {"y": "{results}/toy/a.txt"}}], None,
                             ["toy/a.txt", "rule a", "rule dup_out"]),
        "duplicate name": ([{**rule, "name": "b", "output": {"y": "{results}/other.txt"}}], None, ["duplicate rule name 'b'"]),
        "unknown placeholder": ([{**rule, "name": "bad_ph", "output": {"y": "{nowhere}/x.txt"}}], None,
                                ["rule bad_ph", "{nowhere}"]),
        "placeholder cycle": ([{**rule, "name": "ph_cycle", "output": {"y": "{loop1}/x.txt"}}], {"loop1": "{loop2}", "loop2": "{loop1}"},
                              ["rule ph_cycle", "placeholder cycle", "loop1 -> loop2 -> loop1"]),
        "missing external input": ([], None, ["rule a", "input raw", "studies/data/raw.txt"]),
    }
    for case, (rules, paths, culprits) in cases.items():
        case_tmp = tmp / case.replace(" ", "_")
        make_tree(case_tmp)
        add_rules(case_tmp, rules)
        if paths:
            config = read_config(case_tmp)
            config["paths"].update(paths)
            write_config(case_tmp / "submission/config/config.yaml", config)
        if case == "missing external input":
            (case_tmp / "studies/data/raw.txt").unlink()
        code, out, ran = run(case_tmp)
        assert code != 0 and "Traceback" not in out and all(c in out for c in culprits), f"{case}: {out}"
        assert not Path(results(case_tmp)).exists(), f"{case}: something ran"


def check8(tmp):
    dry = ok(tmp, "--dry-run")
    assert not Path(results(tmp)).exists(), "dry run created files"
    assert dry == ok(tmp) == ["a", "b", "c", "d"], dry
    touch(Path(results(tmp), "toy/a.txt"))
    before = snapshot(results(tmp))
    dry = ok(tmp, "--dry-run")
    assert snapshot(results(tmp)) == before, "dry run changed files"
    real = ok(tmp)
    assert dry == real == ["b", "c", "d"], (dry, real)


def check9(tmp):
    ok(tmp)  # step.py asserts that the JSON it gets equals expected(); a mismatch fails the run
    for name in "abc":
        log = Path(results(tmp), f"logs/{name}.log").read_text()
        assert log.startswith("[env local] python ") and "json ok" in log, log
    on_disk = json.loads(Path(results(tmp), ".rules/b.json").read_text())
    assert on_disk.pop("cmd")[0] == "python" and on_disk == expected(tmp)["b"]
    code, out, _ = run(tmp, "--force", "b", expect=expected(tmp, factor=99))  # the assert in the script is live
    assert code != 0 and "rule JSON differs" in out, out


def check10(tmp):
    ok(tmp)
    assert Path(results(tmp), "ext/d.txt").read_text() == "ext 5.0"
    assert not list((tmp / "submission").rglob("ext.py")), "external script copied into submission/"
    touch(tmp / "external/ext.py")
    ran = ok(tmp)
    assert ran == ["d"], ran


def check11(tmp):
    if not os.access(RSCRIPT, os.X_OK):
        raise NotRun(f"no Rscript at {RSCRIPT}")
    pipeline = tmp / "submission/workflow/pipeline.yaml"
    pipeline.write_text("include: [rules/toy.yaml, rules/toy_r.yaml]\n")
    ran = ok(tmp)
    assert ran == ["a", "b", "c", "d", "r_step"], ran
    assert Path(results(tmp), "toy/r.txt").read_text().strip() == "20"
    assert "tsv ok" in Path(results(tmp), "logs/r_step.log").read_text()
    code, out, _ = run(tmp, "--force", "r_step", TOY_RESULTS="/wrong")  # the asserts in the R script are live
    assert code != 0 and "rule r_step failed" in out, out


CHECKS = {1: "topological order of a chain declared in reverse", 2: "up-to-date rules are skipped",
          3: "touched input reruns the rule and its downstream only", 4: "changed param reruns the rule and its downstream only",
          5: "failing script stops the run with the log tail", 6: "missing or empty output stops the run",
          7: "cycle, duplicate output, duplicate name, unknown placeholder, missing input name the culprit",
          8: "dry run creates nothing and lists what a real run runs", 9: "rule JSON seen by the script equals the resolved values",
          10: "external script via placeholder runs and its mtime counts", 11: "R rule reads input, output and params via rule.R"}

class NotRun(Exception):
    pass


failed = not_run = 0
for number, description in CHECKS.items():
    tmp = Path(tempfile.mkdtemp()).resolve()
    try:
        make_tree(tmp)
        globals()[f"check{number}"](tmp)
        print(f"PASS check {number}: {description}")
    except NotRun as e:
        not_run += 1
        print(f"NOT RUN check {number}: {description} ({e})")
    except AssertionError as e:
        failed += 1
        print(f"FAIL check {number}: {description}\n{e}")
    finally:
        shutil.rmtree(tmp)
print(f"{len(CHECKS) - failed - not_run} passed, {failed} failed, {not_run} not run")
sys.exit(1 if failed else 0)
