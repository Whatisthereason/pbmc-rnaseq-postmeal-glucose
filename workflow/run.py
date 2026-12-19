"""Run the pipeline (the idea of Snakemake, without Snakemake).

    python workflow/run.py [targets...] [--dry-run] [--force RULE ...] [--config PATH]

Rules come from workflow/pipeline.yaml (its include: list of rule files); paths, params and run
environments from config/config.yaml. Each rule declares input, output and params; a rule runs after
the rules that make its inputs. A rule runs if forced, if an output is missing or empty, if an output is
older than an input, the script or the rule's resolved JSON, or if a rule upstream of it runs.
Targets are rule names (default: all rules); put them before --force.
"""
import argparse
import json
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import yaml

WORKFLOW = Path(__file__).resolve().parent
PLACEHOLDER = re.compile(r"\{([^{}]+)\}")
INTERPRETERS = {".py": "python", ".R": "Rscript"}
RULE_KEYS = {"name", "module", "script", "env", "input", "output", "params"}
JSON_KEYS = ("name", "module", "env", "script", "input", "output", "params", "log", "cmd")  # cmd: a new image tag reruns the rule


class PipelineError(Exception):
    pass


def lookup(config, dotted):
    value = config
    for key in dotted.split("."):
        if not isinstance(value, dict) or key not in value:
            raise PipelineError(f"unknown config key '{dotted}'")
        value = value[key]
    return value


def resolve(text, config, extra=None, seen=()):
    """Replace each {key} by extra[key], paths[key] or a dotted config value such as {images.analysis}, recursively."""
    def one(match):
        key = match.group(1)
        if extra and key in extra:
            return extra[key]
        if key in seen:
            raise PipelineError("placeholder cycle: " + " -> ".join(seen + (key,)))
        if key in config["paths"]:
            value = config["paths"][key]
        elif "." in key:
            value = lookup(config, key)
        else:
            raise PipelineError(f"unknown placeholder {{{key}}} in '{text}'")
        return resolve(str(value), config, extra, seen + (key,))
    return PLACEHOLDER.sub(one, str(text))


def resolve_rule(raw, config):
    name = raw.get("name")
    try:
        if not name:
            raise PipelineError("missing field 'name'")
        if set(raw) - RULE_KEYS:
            raise PipelineError(f"unknown fields {sorted(set(raw) - RULE_KEYS)}")
        if raw["env"] not in config["envs"]:
            raise PipelineError(f"unknown env '{raw['env']}'")
        results = resolve("{results}", config)
        script = WORKFLOW / resolve(raw["script"], config)  # an absolute script path stays as it is
        if script.suffix not in INTERPRETERS:
            raise PipelineError(f"script must end in .py or .R: {script}")
        rule = {"name": name, "module": raw.get("module"), "env": raw["env"], "script": str(script),
                "input": {k: resolve(v, config, {"workflow": str(WORKFLOW)}) for k, v in (raw.get("input") or {}).items()},
                "output": {k: resolve(v, config, {"workflow": str(WORKFLOW)}) for k, v in (raw.get("output") or {}).items()},
                "params": {k: lookup(config, v) for k, v in (raw.get("params") or {}).items()},
                "log": f"{results}/logs/{name}.log", "json": f"{results}/.rules/{name}.json"}
        if not rule["output"]:
            raise PipelineError("declares no output")
        extra = {"interpreter": INTERPRETERS[script.suffix], "script": str(script), "json": rule["json"],
                 "workflow": str(WORKFLOW)}
        rule["cmd"] = [resolve(part, config, extra) for part in config["envs"][raw["env"]]]
    except KeyError as e:
        raise PipelineError(f"rule {name}: missing field {e}") from None
    except PipelineError as e:
        raise PipelineError(f"rule {name}: {e}") from None
    return rule


def load_rules(config):
    pipeline = yaml.safe_load((WORKFLOW / "pipeline.yaml").read_text()) or {}
    rules = {}
    for include in pipeline.get("include") or []:
        for raw in yaml.safe_load((WORKFLOW / include).read_text())["rules"]:
            if raw.get("name") in rules:
                raise PipelineError(f"duplicate rule name '{raw.get('name')}' (in {include})")
            rules[raw.get("name")] = resolve_rule(raw, config)
    return rules


def build_graph(rules):
    producer = {}
    for rule in rules.values():
        for path in rule["output"].values():
            path = os.path.normpath(path)
            if path in producer:
                raise PipelineError(f"output {path} declared by both rule {producer[path]} and rule {rule['name']}")
            producer[path] = rule["name"]
    deps = {name: {producer[os.path.normpath(p)] for p in rule["input"].values() if os.path.normpath(p) in producer}
            for name, rule in rules.items()}
    return producer, deps


def topological(deps):
    """Rules in dependency order; among rules ready at the same time, the one declared first."""
    order, done = [], set()
    while len(order) < len(deps):
        ready = [name for name in deps if name not in done and deps[name] <= done]
        if not ready:
            # every remaining rule waits for another remaining one, so following waits must come back to a rule
            path = [next(name for name in deps if name not in done)]
            while path.count(path[-1]) < 2:
                path.append(sorted(deps[path[-1]] - done)[0])
            raise PipelineError("cycle: " + " -> ".join(path[path.index(path[-1]):]))
        order.append(ready[0])
        done.add(ready[0])
    return order


def upstream_closure(targets, deps):
    todo, seen = list(targets), set()
    while todo:
        name = todo.pop()
        if name not in seen:
            seen.add(name)
            todo.extend(deps[name])
    return seen


def rule_json(rule):
    return json.dumps({k: rule[k] for k in JSON_KEYS}, indent=2) + "\n"


def flat(key, value):
    """(key, text) rows for the R side: nested dicts as dotted keys, lists joined by ','."""
    if isinstance(value, dict):
        return [row for k, v in value.items() for row in flat(f"{key}.{k}", v)]
    text = ",".join(map(str, value)) if isinstance(value, list) else str(value)
    if "\t" in text or "\n" in text:
        raise PipelineError(f"value of {key} contains a tab or newline")
    return [(key, text)]


def rule_tsv(rule):
    rows = [(section, *row) for section in ("input", "output", "params")
            for k, v in rule[section].items() for row in flat(k, v)]
    return "".join("\t".join(row) + "\n" for row in [("section", "key", "value"), *rows, ("log", "path", rule["log"])])


def mtime(path):
    return os.stat(path).st_mtime_ns


def why_run(rule, ran, forced, deps):
    """The reason this rule must run, or None if it is up to date."""
    outputs = list(rule["output"].values())
    if rule["name"] in forced:
        return "forced"
    if os.path.exists(rule["json"] + ".running"):
        return "its last run did not finish"
    for path in outputs:
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            return f"output missing or empty: {path}"
    if deps[rule["name"]] & ran:
        return "upstream rule runs: " + ", ".join(sorted(deps[rule["name"]] & ran))
    if not os.path.exists(rule["json"]) or Path(rule["json"]).read_text() != rule_json(rule):
        return "rule JSON new or changed (paths, params or script path)"
    newest = max([*rule["input"].values(), rule["script"], rule["json"]], key=mtime)
    oldest = min(outputs, key=mtime)
    return f"{newest} is newer than {oldest}" if mtime(oldest) < mtime(newest) else None


def run_rule(rule):
    if not os.path.exists(rule["json"]) or Path(rule["json"]).read_text() != rule_json(rule):
        Path(rule["json"]).parent.mkdir(parents=True, exist_ok=True)
        Path(rule["json"]).write_text(rule_json(rule))
    Path(rule["json"]).with_suffix(".tsv").write_text(rule_tsv(rule))
    for path in [*rule["output"].values(), rule["log"]]:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(rule["json"] + ".running").touch()  # removed only on success, so a crash or kill means "not done"
    env = {**os.environ, "PYTHONPATH": str(WORKFLOW), "PIPELINE_WORKFLOW": str(WORKFLOW)}
    with open(rule["log"], "w") as log:
        log.write(f"[env {rule['env']}] {shlex.join(rule['cmd'])}\n")
        log.flush()
        code = subprocess.run(rule["cmd"], stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    empty = [p for p in rule["output"].values() if not os.path.exists(p) or os.path.getsize(p) == 0]
    if code or empty:
        tail = "\n".join(Path(rule["log"]).read_text().splitlines()[-30:])
        problem = f"exit code {code}" if code else "missing or empty output: " + ", ".join(empty)
        raise PipelineError(f"rule {rule['name']} failed ({problem}); last lines of {rule['log']}:\n{tail}")
    os.remove(rule["json"] + ".running")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("targets", nargs="*", help="rule names (default: all)")
    parser.add_argument("--dry-run", action="store_true", help="list the rules that would run, with reasons")
    parser.add_argument("--force", nargs="+", default=[], metavar="RULE", help="run these rules even if up to date")
    parser.add_argument("--config", default=WORKFLOW.parent / "config" / "config.yaml")
    args = parser.parse_args()

    config = yaml.safe_load(Path(args.config).read_text())
    rules = load_rules(config)
    producer, deps = build_graph(rules)
    order = topological(deps)
    unknown = [name for name in args.targets + args.force if name not in rules]
    if unknown:
        raise PipelineError(f"unknown rule(s): {', '.join(unknown)}")
    wanted = upstream_closure(args.targets or list(rules), deps)
    for name in [n for n in order if n in wanted]:
        for key, path in rules[name]["input"].items():
            if os.path.normpath(path) not in producer and not os.path.exists(path):
                raise PipelineError(f"rule {name}: input {key} = {path} is neither an output of a rule nor an existing file")
        if not os.path.exists(rules[name]["script"]):
            raise PipelineError(f"rule {name}: script not found: {rules[name]['script']}")

    ran = set()
    for name in [n for n in order if n in wanted]:
        reason = why_run(rules[name], ran, set(args.force), deps)
        if reason:
            print(f"rule {name} ({reason})", flush=True)
            ran.add(name)
            if not args.dry_run:
                run_rule(rules[name])
    print(f"{'would run' if args.dry_run else 'ran'} {len(ran)} rule(s)" if ran else "nothing to run: all up to date")


if __name__ == "__main__":
    try:
        main()
    except PipelineError as e:
        sys.exit(f"ERROR: {e}")
