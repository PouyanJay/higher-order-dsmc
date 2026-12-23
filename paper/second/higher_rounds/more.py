"""Harder looks at the cases that decide the question.

    python more.py free s p most starts     # any signs: does a method of s stages and order p exist at all?
    python more.py signs s p most r starts  # nonnegative weights up to the step r, many starts
"""
import sys

import numpy as np

from search import Conditions, look, solve

if sys.argv[1] == "free":
    s, p, most, starts = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]) or None, int(sys.argv[5])
    cond = Conditions(p, most)
    low = np.tril_indices(s, -1)

    def fun(x):
        A = np.zeros((s, s))
        A[low] = x[:len(low[0])]
        return cond(A, x[len(low[0]):])

    rng = np.random.default_rng(1)
    costs = []
    for k in range(starts):
        x, cost = solve(fun, rng.normal(size=len(low[0]) + s) * 10.0 ** rng.uniform(-1.0, 0.3), turns=500)
        costs.append(np.sqrt(cost))
        if cost < 1e-24:
            break
    print("any signs, s=%d p=%d most=%s: %d conditions, %d free; %d starts, least residual %.2e, reached zero: %s" % (
        s, p, most, len(cond.wanted), len(low[0]) + s, len(costs), min(costs), min(costs) < 1e-12))
else:
    s, p, most, r, starts = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]) or None, float(sys.argv[5]), int(sys.argv[6])
    look(s, p, most, r, starts, seed=7)
