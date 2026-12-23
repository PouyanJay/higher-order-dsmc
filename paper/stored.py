"""The stored results of the tests (results/*.json), for the figures."""

import glob
import json
import os
import sys

from style import ROOT

sys.path.insert(0, os.path.join(ROOT, "gpu"))

NAMES = {"bird": "bird-batches", "hdsmc-1": "nanbu"}


def test(name):
    with open(os.path.join(ROOT, "results", name + ".json")) as f:
        out = json.load(f)
    out = out.get("ok", out)
    for curve in out["curves"]:
        curve["method"] = NAMES.get(curve["method"], curve["method"])
    return out


def curves(name, quantity, exactly=False):
    """The curves of a test whose quantity begins so."""
    return [c for c in test(name)["curves"] if c["quantity"] == quantity or (not exactly and c["quantity"].startswith(quantity))]


def card(*patterns):
    """The runs of the result files of the card that fit the patterns,
    a later one in the place of an earlier."""
    runs = {}
    for pattern in patterns:
        for path in sorted(glob.glob(os.path.join(ROOT, "results", "gpu", pattern))):
            with open(path) as f:
                for run in json.load(f)["runs"]:
                    if "stopped" not in run:
                        runs[(run["card"].split(",")[0], run["id"], run["seed"])] = run
    return list(runs.values())


def mean_and_error(values):
    n = len(values)
    mean = sum(values) / n
    return mean, (sum((v - mean) ** 2 for v in values) / (n - 1) / n) ** 0.5 if n > 1 else 0.0
