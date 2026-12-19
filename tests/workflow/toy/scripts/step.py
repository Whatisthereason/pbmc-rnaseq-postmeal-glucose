"""Toy step: output = (sum of inputs) * factor. Asserts the rule JSON equals what the test built by hand."""
import json
import os
import sys

from lib.rule import load

rule = load()
with open(sys.argv[1]) as f:
    seen = json.load(f)
assert seen.pop("cmd") == ["python", rule.script, sys.argv[1]], "cmd in rule JSON"  # env command, kept so a new image reruns
expected = json.loads(os.environ["TOY_EXPECT"])[rule.name]
assert seen == expected, f"rule JSON differs:\nseen     {seen}\nexpected {expected}"
assert {k: v for k, v in json.loads(json.dumps(rule, default=vars)).items() if k != "cmd"} == seen, "load() lost or changed a field"

value = sum(float(open(p).read()) for p in vars(rule.input).values()) * getattr(rule.params, "factor", 1)
for path in vars(rule.output).values():
    with open(path, "w") as f:
        f.write("" if os.environ.get("TOY_EMPTY") == rule.name else str(value))
print("json ok; value", value)
if os.environ.get("TOY_FAIL") == rule.name:
    print("toy failure marker")
    sys.exit(3)
