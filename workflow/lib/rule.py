"""The rule a script runs, as written by workflow/run.py: rule.input.x, rule.output.y, rule.params.z, rule.log."""
import json
import sys
from types import SimpleNamespace


def load(path=None):
    """Read the resolved rule JSON (default: the path in argv[1]); nested dicts become attribute objects."""
    with open(path or sys.argv[1]) as f:
        return json.load(f, object_hook=lambda d: SimpleNamespace(**d))
