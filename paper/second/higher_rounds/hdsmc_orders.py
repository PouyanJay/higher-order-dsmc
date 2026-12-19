"""H-DSMC at the orders 2 to 8 on the same test as the Runge-Kutta rounds.

The step of the order m is sum_j a_j(z) f_j over Wild's groups f_0 .. f_m,
with a_j the Taylor polynomial of degree m of e^-z (1 - e^-z)^j, here in
exact fractions. It is run on the equation of verify_rounds.py against
Wild's sum, and its order is read from how the error falls. Also: the least
share at the longest step 2 / (m + 1), and just beyond it.
"""
from fractions import Fraction
from math import factorial

import numpy as np

from verify_rounds import B, D, T, TRUTH, start


def shares(m):
    """a_j as lists of the coefficients of z^0 .. z^m."""
    cut = lambda p: p[:m + 1]
    mul = lambda p, q: cut([sum(p[i] * q[k - i] for i in range(k + 1) if i < len(p) and k - i < len(q)) for k in range(m + 1)])
    e = [Fraction((-1) ** k, factorial(k)) for k in range(m + 1)]
    tau = [Fraction(0)] + [-x for x in e[1:]]
    out, power = [], [Fraction(1)] + [Fraction(0)] * m
    for j in range(m + 1):
        out.append(mul(e, power))
        power = mul(power, tau)
    return out


def value(poly, z):
    return float(sum(c * Fraction(z) ** k for k, c in enumerate(poly)))


def step(f, z, a):
    groups = [f]
    for k in range(len(a) - 1):
        groups.append(sum(np.einsum("ijk,j,k->i", B, groups[j], groups[k - j]) for j in range(k + 1)) / (k + 1))
    return sum(value(a[j], z) * groups[j] for j in range(len(a)))


if __name__ == "__main__":
    for m in range(2, 9):
        a = shares(m)
        assert all(sum(a[j][k] for j in range(m + 1)) == (1 if k == 0 else 0) for k in range(m + 1))  # the shares add up to one
        errs = []
        for n in (1, 2, 4, 8, 16):
            f = start.copy()
            for _ in range(n):
                f = step(f, Fraction(2, n), a)
            errs.append(np.abs(f - TRUTH).sum())
        sl = [np.log2(errs[i] / errs[i + 1]) if errs[i + 1] > 3e-13 else float("nan") for i in range(4)]
        longest = Fraction(2, m + 1)
        print("order %d: %d rounds, %d groups, longest step %.3f; least share there %.1e, at 1.01 times it %.1e; slopes %s" % (
            m, m, m + 1, longest, min(value(p, longest) for p in a), min(value(p, longest * Fraction(101, 100)) for p in a),
            " ".join("%.2f" % s for s in sl)))
