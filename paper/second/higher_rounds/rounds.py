"""Rounds against accuracy, in a gas at rest in space (no flight).

As in the paper's Section 10: the stress of Maxwell molecules that scatter
evenly relaxes at the rate 1/2. A mean collision time is made in k equal
steps; the error is that of the stress at its end, relative. A scheme may
not take a step longer than the one that keeps its shares nonnegative.
For each error wanted: the fewest rounds in a mean collision time.
"""
import math
from fractions import Fraction

import numpy as np

from search import butcher

RATE = 0.5


def taylor(m):
    return lambda x: sum((-x) ** k / math.factorial(k) for k in range(m + 1))


def found(name):
    data = np.load(name)
    s = int(name.split("-")[1])
    A, b, _, _ = butcher(data[1:], s, data[0])
    coef = [1.0] + [float(b @ np.linalg.matrix_power(A, k) @ np.ones(s)) for k in range(s)]
    return (lambda x: sum(c * (-x) ** k for k, c in enumerate(coef))), float(data[0]), coef


schemes = []  # name, rounds in a step, longest step, share left
for m in range(1, 8):
    schemes.append(("H-DSMC %d" % m, m, 1.0 if m == 1 else 2.0 / (m + 1), taylor(m)))
schemes.append(("Runge-Kutta 2, 2 rounds", 2, 1.0, taylor(2)))
schemes.append(("Runge-Kutta 3, 3 rounds", 3, 1.0, taylor(3)))
for name, label in (("found-4-4-2.npy", "found: order 4, 4 rounds"), ("found-5-4-2.npy", "found: order 4, 5 rounds"),
                    ("found-6-5-2.npy", "found: order 5, 6 rounds"), ("found-7-5-2.npy", "found: order 5, 7 rounds")):
    r, longest, coef = found(name)
    schemes.append((label, int(name.split("-")[1]), longest, r))
    print("%s: longest step %.4f, share left 1 - x + ... with coefficients times k!: %s" % (
        label, longest, " ".join("%.4f" % (c * math.factorial(k)) for k, c in enumerate(coef))))

print()
print("control, the paper's numbers (Nanbu 13, 126, 1251; order 2: 2 and 5; order 4: 3):")


def steps_for(share, longest, wanted, most=10 ** 7):
    """The fewest equal steps: the error falls as the steps grow, so by halving."""
    off = lambda k: abs(share(RATE / k) ** k / math.exp(-RATE) - 1.0)
    low = max(1, math.ceil(1.0 / longest - 1e-12))
    if off(low) <= wanted:
        return low
    high = low
    while off(high) > wanted:
        high *= 2
        if high > most:
            return None
    while high - low > 1:
        mid = (low + high) // 2
        if off(mid) <= wanted:
            high = mid
        else:
            low = mid
    return high


for name, wanted in (("H-DSMC 1", 1e-2), ("H-DSMC 1", 1e-3), ("H-DSMC 1", 1e-4), ("H-DSMC 2", 1e-2), ("H-DSMC 2", 1e-3), ("H-DSMC 4", 1e-4)):
    s = next(x for x in schemes if x[0] == name)
    k = steps_for(s[3], s[2], wanted)
    print("   %s, %g: %d steps" % (name, wanted, k))

print()
wants = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
print("%-28s %8s %7s  " % ("scheme", "longest", "fewest") + " ".join("%9s" % ("%g%%" % (100 * w)) for w in wants))
print("%-28s %8s %7s  " % ("", "step", "rounds") + " ".join("%9s" % "rounds" for w in wants))
for name, per, longest, share in schemes:
    row = []
    for w in wants:
        k = steps_for(share, longest, w)
        row.append("%9s" % ("%d" % (k * per) if k else "-"))
    least = math.ceil(1.0 / longest - 1e-12) * per
    print("%-28s %8.3f %7d  %s" % (name, longest, least, " ".join(row)))

print()
print("error of the stress at the fewest rounds each scheme allows (its longest step that divides the time):")
for name, per, longest, share in schemes:
    k = math.ceil(1.0 / longest - 1e-12)
    print("   %-28s %3d rounds, error %.1e" % (name, k * per, abs(share(RATE / k) ** k / math.exp(-RATE) - 1.0)))
