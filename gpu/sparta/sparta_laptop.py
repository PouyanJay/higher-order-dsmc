"""The cylinder by SPARTA on a laptop, at the two lower densities.

    python3 gpu/sparta/sparta_laptop.py path/to/spa_serial [a b c]

One processor to a run, 20 to 60 minutes each. The cells are a mean free
path wide at the most, and half of one in the run c, which has other random
numbers. The middle density in narrower cells is run by sparta_modal.py. The results go to results/gpu/sparta-laptop-cylinder.json.
"""

import json
import os
import sys
import tempfile

import sparta_runs

OUT = os.path.join(os.path.dirname(os.path.dirname(sparta_runs.HERE)), "results", "gpu", "sparta-laptop-cylinder.json")
RUNS = {
    "a": dict(label=0.25, particles=2000000, settle=30.0, time=100.0, coarse=1000, levels=5, timed=100),
    "c": dict(label=0.25, particles=2000000, settle=30.0, time=100.0, coarse=1000, levels=6, fine=2.0, timed=100, seed=2),
    "b": dict(label=0.05, particles=5000000, settle=60.0, time=100.0, coarse=1000, levels=6, timed=100),
}


def keep(name, result):
    """Put one run into the file, in the place of an earlier one."""
    kept = {"card": "one processor of a laptop", "runs": []}
    if os.path.exists(OUT):
        with open(OUT) as f:
            kept = json.load(f)
    words = result["command"].split()
    result["command"] = " ".join([os.path.basename(words[0])] + words[1:])
    result["asked"] = dict(RUNS[name], flow="cylinder", name=name)
    kept["runs"] = [r for r in kept["runs"] if r["asked"]["name"] != name] + [result]
    kept["runs"].sort(key=lambda r: list(RUNS).index(r["asked"]["name"]))
    with open(OUT, "w") as f:
        json.dump(kept, f, indent=1)


if __name__ == "__main__":
    for name in sys.argv[2:] or RUNS:
        folder = tempfile.mkdtemp()
        keep(name, sparta_runs.made(sparta_runs.cylinder(**RUNS[name]), [sys.argv[1]], folder=folder, say=lambda line: print(line, flush=True)))
