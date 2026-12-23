"""A check of the methods that rounds_search.py found, which does not use the
trees. Each method is run on an equation like ours, f' = B(f, f) - f on 12
states with a random table B that takes two distributions to a distribution,
and its order is read from how the error falls when the step is halved.

The exact answer is Wild's sum itself, f(t) = sum_k e^-t (1 - e^-t)^k f_k,
which has positive terms only. Also read from the numbers of each method:
the rounds it needs (its longest chain of stages that wait for one another),
and its least weight. Controls: the coefficient that weighs most, moved by a
thousandth, must lose the order; a classic method of the order 4 must show the order 4.

    python verify_rounds.py rounds-*.npy
"""
import sys

import numpy as np

from rounds_search import Shape
from trees import residuals

rng = np.random.default_rng(3)
D, T = 12, 2.0
B = rng.random((D, D, D)) ** 3
B = B + B.transpose(0, 2, 1)
B /= B.sum(0)
start = rng.random(D) ** 2
start /= start.sum()
F = lambda f: np.einsum("ijk,j,k->i", B, f, f) - f


def wild(t, terms=400):
    f = np.zeros((terms, D))
    f[0] = start
    for k in range(terms - 1):
        f[k + 1] = np.einsum("ijk,aj,ak->i", B, f[:k + 1], f[k::-1]) / (k + 1)
    tau = 1.0 - np.exp(-t)
    return np.exp(-t) * (tau ** np.arange(terms)) @ f


def run(A, b, steps):
    f, h = start.copy(), T / steps
    for _ in range(steps):
        ks = []
        for i in range(len(b)):
            ks.append(F(f + h * sum(A[i, j] * ks[j] for j in range(i) if A[i, j] != 0.0)))
        f = f + h * sum(b[i] * ks[i] for i in range(len(b)))
    return f


TRUTH = wild(T)


def slopes(A, b, counts=(1, 2, 4, 8, 16)):
    errs = [np.abs(run(A, b, n) - TRUTH).sum() for n in counts]
    return errs, [np.log2(errs[i] / errs[i + 1]) if errs[i + 1] > 3e-13 else float("nan") for i in range(len(errs) - 1)]


def chain(A):
    deep = [1] * len(A)
    for i in range(len(A)):
        for j in range(i):
            if abs(A[i, j]) > 1e-12:
                deep[i] = max(deep[i], deep[j] + 1)
    return max(deep)


def order_of(A, b, most, top=8):
    p = 0
    while p < top and np.abs(residuals(A, b, p + 1, most)).max() < 1e-8:
        p += 1
    return p


if __name__ == "__main__":
    classic = (np.array([[0, 0, 0, 0], [.5, 0, 0, 0], [0, .5, 0, 0], [0, 0, 1., 0]]), np.array([1, 2, 2, 1]) / 6.0)
    errs, sl = slopes(*classic)
    print("Wild's sum against a classic method in 4096 steps: they differ by %.1e" % np.abs(run(*classic, 4096) - TRUTH).sum())
    print("control, classic method of the order 4: slopes %s" % " ".join("%.2f" % s for s in sl))
    for name in sys.argv[1:]:
        data = np.load(name)
        p, most, shape = name[:-4].split("-")[1:]
        shape = Shape([int(a) for a in shape.split("_")])
        A, b, P, v = (z[0] for z in shape.butcher(data[None, 1:], data[0]))
        errs, sl = slopes(A, b)
        A2 = A.copy()
        # the coefficient that weighs most in the result: a stage that is hardly used would hide the fault
        i, j = np.unravel_index(np.argmax(A * b[:, None]), A.shape)
        A2[i, j] += 1e-3
        _, sl2 = slopes(A2, b)
        print("%-34s step up to %.4f | rounds by the chain %d (laid out in %d), stages %d | least weight %.0e | order by trees: quadratic %d, general %d | slopes %s | one coefficient moved: %s" % (
            name, data[0], chain(A), len(shape.rounds), shape.s, min(P.min(), v.min()), order_of(A, b, 2), order_of(A, b, None),
            " ".join("%.2f" % s for s in sl), " ".join("%.2f" % s for s in sl2)))
