"""A second pass on a near miss of rounds_search.py.

A method with the fewest stages often has some weights that are exactly
zero. Drawn as squares, such a weight is reached only slowly, and the first
pass gives up. Here the weights that are nearly zero are set to zero and
held there, and the rest is solved again with patience.

    python polish.py near-7-2-1_2_2_2_2_2_2.npy ...
"""
import sys

import numpy as np

from rounds_search import Conditions, Shape, solve


def polish(shape, cond, r, x, small=1e-4, turns=4000):
    x = x.copy()
    for i, cols, at in shape.rows:  # the squares of a row, as shares of the row
        w = x[at:at + len(cols) + 1] ** 2
        x[at:at + len(cols) + 1] = np.sqrt(w / w.sum())
    held = x ** 2 < small
    free = np.flatnonzero(~held)
    x[held] = 0.0

    def fun(y):
        z = np.zeros((y.shape[0], len(x)))
        z[:, free] = y
        return cond(*shape.butcher(z, r)[:2])

    y, cost = solve(fun, x[free], turns=turns, patient=0.9999)
    x[free] = y
    return x, cost, int(held.sum())


if __name__ == "__main__":
    for name in sys.argv[1:]:
        data = np.load(name)
        p, most, word = name[:-4].split("-")[1:]
        shape = Shape([int(a) for a in word.split("_")])
        cond = Conditions(int(p), None if most == "None" else int(most))
        r, x = data[0], data[1:]
        before = np.sqrt((cond(*shape.butcher(x[None], r)[:2])[0] ** 2).sum())
        best = (np.inf, None, 0)
        for small in (1e-8, 1e-5, 1e-4, 1e-3, 1e-2):
            z, cost, held = polish(shape, cond, r, x, small)
            if cost < best[0]:
                best = (cost, z, held)
            if cost < 1e-24:
                break
        cost, z, held = best
        print("%s: residual %.2e before, %.2e after, with %d weights held at zero, FOUND: %s" % (name, before, np.sqrt(cost), held, cost < 1e-24), flush=True)
        if cost < 1e-24:
            np.save("rounds-" + name[5:], np.concatenate([[r], z]))
