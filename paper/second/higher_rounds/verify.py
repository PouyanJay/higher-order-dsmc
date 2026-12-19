"""A check of the methods that the search found, which does not use the
trees: the method is run on an equation like ours, and its order is read
from how the error falls when the step is halved.

The equation: f' = B(f, f) - f on 12 states, B a random table that takes
two distributions to a distribution (as a collision does). The control: the
same with a table of three, f' = C(f, f, f) - f, which is not quadratic.
There a method built for a quadratic equation must lose its order.
"""
import sys

import numpy as np

from search import butcher
from trees import residuals

rng = np.random.default_rng(3)
D = 12
B = rng.random((D, D, D)) ** 3
B = B + B.transpose(0, 2, 1)
B /= B.sum(0)
C = rng.random((D, D, D, D)) ** 3
C /= C.sum(0)
start = rng.random(D) ** 2
start /= start.sum()

two = lambda f: np.einsum("ijk,j,k->i", B, f, f) - f
three = lambda f: np.einsum("ijkl,j,k,l->i", C, f, f, f) - f


def step(F, f, h, A, b):
    ks = []
    for i in range(len(b)):
        ks.append(F(f + h * sum(A[i, j] * ks[j] for j in range(i))))
    return f + h * sum(b[i] * ks[i] for i in range(len(b)))


CLASSIC = (np.array([[0, 0, 0, 0], [.5, 0, 0, 0], [0, .5, 0, 0], [0, 0, 1., 0]]), np.array([1, 2, 2, 1]) / 6.0)


def run(F, steps, A, b, T=1.0):
    f = start.copy()
    least = f.min()
    for _ in range(steps):
        f = step(F, f, T / steps, A, b)
        least = min(least, f.min())
    return f, least


truth = {F: run(F, 4096, *CLASSIC)[0] for F in (two, three)}


def slopes(F, A, b, counts):
    errs = [np.abs(run(F, n, A, b)[0] - truth[F]).sum() for n in counts]
    return errs, [np.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)]


def order_of(A, b, most):
    p = 0
    while p < 7 and np.abs(residuals(A, b, p + 1, most)).max() < 1e-9:
        p += 1
    return p


def report(name, A, b, counts=(2, 4, 8, 16, 32)):
    print("%s: order by the trees, quadratic %d, general %d" % (name, order_of(A, b, 2), order_of(A, b, None)))
    for word, F in (("quadratic", two), ("cubic (control)", three)):
        errs, sl = slopes(F, A, b, counts)
        print("   %-16s errors %s   slopes %s" % (word, " ".join("%.1e" % e for e in errs), " ".join("%.2f" % s for s in sl)))


report("classic method of the order 4 (control)", *CLASSIC)
for name in sys.argv[1:]:
    data = np.load(name)
    s = int(name.split("-")[1])
    r = data[0]
    A, b, P, v = butcher(data[1:], s, r)
    print()
    print("%s: longest step %.4f; least weight in P %.1e, in v %.1e; rows of P and v add to %s" % (name, r, P[np.tril_indices(s + 1, -1)].min(), v.min(), np.round((P.sum(1) + v), 12).tolist()))
    report(name, A, b)
    # the weights stay a distribution up to the step r, on the quadratic equation
    for h in (r, 0.5 * r):
        f, least = run(two, 3, A, b, T=3 * h)
        print("   three steps of %.3f: least share of a state %.2e, shares add to %.12f" % (h, least, f.sum()))
    # a fault that must be caught: one coefficient moved by a thousandth
    A2 = A.copy()
    A2[-1, 0] += 1e-3
    errs, sl = slopes(two, A2, b, (2, 4, 8, 16, 32))
    print("   with one coefficient moved by 0.001 (must lose the order): slopes %s; order by the trees %d" % (" ".join("%.2f" % s for s in sl), order_of(A2, b, 2)))
