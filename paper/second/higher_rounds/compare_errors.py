"""H-DSMC beside the Runge-Kutta rounds of the same order, orders 2 to 6.

Two questions, on the test equation of verify_rounds.py (12 states, a random
collision table, the exact answer by Wild's sum; it is not a gas of particles):

1. Near equilibrium a relaxation is linear, and a step multiplies a quantity
   that decays at the rate x by a polynomial in x. For H-DSMC it is the Taylor
   polynomial of e^-x of the degree m. Is it the same for each found method?
   Printed: the largest difference of the coefficients up to x^m, and the
   largest coefficient beyond x^m (zero means: the same polynomial).
2. Far from equilibrium: the error after the time 2 at the same step, and its
   ratio to that of H-DSMC.

Control: the classic method of the order 4 has the Taylor polynomial of the
degree 4 and must show it; a coefficient moved by a thousandth must not.
"""
import glob
from fractions import Fraction
from math import factorial

import numpy as np

from hdsmc_orders import shares, step
from rounds_search import Shape
from verify_rounds import TRUTH, chain, run, start


def polynomial(A, b, m):
    """Coefficients of x^k in 1 + sum_k x^k b.A^(k-1).e against 1/k!."""
    v, low, high = np.ones(len(b)), 0.0, 0.0
    for k in range(1, len(b) + 1):
        c = b @ v
        if k <= m:
            low = max(low, abs(c - 1.0 / factorial(k)))
        else:
            high = max(high, abs(c))
        v = A @ v
    return low, high


def hdsmc(m, n):
    a, f = shares(m), start.copy()
    for _ in range(n):
        f = step(f, Fraction(2, n), a)
    return np.abs(f - TRUTH).sum()


known = {
    2: [("Heun, 2 stages", np.array([[0, 0], [1., 0]]), np.array([.5, .5]), 1.0)],
    3: [("Shu and Osher, 3 stages", np.array([[0, 0, 0], [1., 0, 0], [.25, .25, 0]]), np.array([1, 1, 4]) / 6.0, 1.0)],
}
classic = (np.array([[0, 0, 0, 0], [.5, 0, 0, 0], [0, .5, 0, 0], [0, 0, 1., 0]]), np.array([1, 2, 2, 1]) / 6.0)
print("control, classic order 4: coefficients off by %.1e, beyond x^4 %.1e" % polynomial(*classic, 4))
moved = classic[0].copy(); moved[3, 2] += 1e-3
print("control, one coefficient moved: off by %.1e" % polynomial(moved, classic[1], 4)[0])

for m in range(2, 7):
    methods = list(known.get(m, []))
    for name in sorted(glob.glob("rounds-%d-2-*.npy" % m)):
        data = np.load(name)
        shape = Shape([int(a) for a in name[:-4].split("-")[3].split("_")])
        A, b, P, v = (z[0] for z in shape.butcher(data[None, 1:], data[0]))
        methods.append(("%d stages in %d rounds" % (shape.s, chain(A)), A, b, data[0]))
    limit = 2.0 / (m + 1)
    print("\norder %d. H-DSMC: %d rounds, step up to %.3f" % (m, m, limit))
    for n in (8, 16):
        h = 2.0 / n
        e0 = hdsmc(m, n)
        print("  step %.3f: H-DSMC error %.2e%s" % (h, e0, "" if h <= limit + 1e-12 else "  (beyond its longest step)"))
        for label, A, b, r in methods:
            e = np.abs(run(A, b, n) - TRUTH).sum()
            low, high = polynomial(A, b, m)
            print("     %-26s step up to %.3f | error %.2e = %.2f of H-DSMC%s | linear part: off %.0e, beyond %.0e" % (
                label, r, e, e / e0, "" if h <= r + 1e-9 else " (beyond its step)", low, high))
