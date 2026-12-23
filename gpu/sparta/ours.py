"""Our code beside SPARTA: the same gas on the same card, a call at a time.

    python3 ours.py checks
    python3 ours.py 100000000 500

sparta_modal.py calls this in turn with SPARTA (`--what beside`), each in
a process of its own, so that the two have the card to themselves and
neither is timed on a better one. What comes out is printed as JSON, a
line to a run.
"""

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import cupy  # noqa: E402

import flow  # noqa: E402
import flow_checks  # noqa: E402
import flow_experiment  # noqa: E402
from flow_backends import FlowGpu  # noqa: E402

SCHEMES = ("bird-cells", "bird-batches", "hdsmc-2", "hdsmc-3")


def make(particles):
    cupy.get_default_memory_pool().free_all_blocks()
    return FlowGpu(particles)


def timed(particles, per_cell, zeta=0.3):
    # 200 cells across the gap, as in block F1 of flow_experiment.py.
    copies = particles // (200 * per_cell)
    gap = flow.FLOWS["shear"](copies, per_cell, zeta)
    assert gap.particles == particles
    backend = make(particles)
    for name in SCHEMES:
        run = {
            "block": "beside", "id": "beside-%d-%d-%s" % (particles, per_cell, name), "what": "timing", "flow": "shear",
            "contestant": name, "copies": copies, "per_cell": per_cell, "zeta": zeta, "cost": 1,
            "particles": gap.particles, "cells": gap.cells,
        }
        flow_experiment.some_runs(
            lambda _: backend, [run], say=lambda line: None,
            done=lambda result: print("RESULT " + json.dumps(result), flush=True), made={},
        )


if __name__ == "__main__":
    if sys.argv[1] == "checks":
        report = flow_checks.all_flow_checks(make, 4000000, say=lambda line: None)
        print("RESULT " + json.dumps({"checks": len(report.lines), "failed": report.failed}))
    else:
        timed(int(sys.argv[1]), int(sys.argv[2]))
