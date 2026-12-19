"""Toy external script (stands for code kept outside submission/): copies its input."""
from lib.rule import load

rule = load()
with open(rule.input.src) as f, open(rule.output.out, "w") as out:
    out.write("ext " + f.read())
