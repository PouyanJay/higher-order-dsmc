"""How long the paths of the colliding pairs of argon are.

    python3 path_lengths.py

A pair of a gas at rest that passes the test has the relative speed g, in
units of twice the thermal speed over the root of two, with the chance
g^3 exp(-g^2), and passes the other atom anywhere in the circle of the
reach. Each such pair is followed by the kernel that the flows use
(kernels.h), and the steps that it takes are counted. Written to
results/gpu/path-lengths.json: how many pairs take so many steps, and the
first few thousand as they were drawn, for a picture of the threads of a
round (paper/figure_waiting.py). It takes a laptop a few seconds.
"""

import collections
import json
import math
import os
import random

import gases
from flow_backends import FlowCpu

PAIRS, KEPT = 400000, 6000


def main():
    gas = gases.atoms_followed()
    cpu = FlowCpu(16)
    rng = random.Random(1)
    lengths = []
    for _ in range(PAIRS):
        energy = gas.well * rng.gammavariate(2.0, 1.0)
        impact = gas.reach * math.sqrt(rng.random())
        lengths.append(int(cpu.path(impact, energy, gas.reach, gas.stride, False)[2]))
    ordered = sorted(lengths)
    out = {
        "gas": gas.name, "pairs": PAIRS, "straight": 2.0 * gas.reach / gas.stride, "stride": gas.stride, "reach": gas.reach,
        "well": gas.well, "mean": sum(lengths) / PAIRS, "middle": ordered[PAIRS // 2], "longest": ordered[-1],
        "one_in_a_hundred_over": ordered[int(0.99 * PAIRS)], "one_in_ten_thousand_over": ordered[int(0.9999 * PAIRS)],
        "counts": sorted(collections.Counter(lengths).items()), "as_drawn": lengths[:KEPT],
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "gpu", "path-lengths.json")
    with open(path, "w") as f:
        json.dump(out, f)
    print({k: v for k, v in out.items() if k not in ("counts", "as_drawn")})


if __name__ == "__main__":
    main()
