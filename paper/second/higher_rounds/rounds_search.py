"""Runge-Kutta rounds with several stages in one round.

Two stages that do not wait for each other can be made in the same round, on
different parts of the gas. So what a method costs in rounds is its longest
chain of stages, not the number of its stages. Here the stages are laid out
in rounds beforehand: a stage of a round may use the stages of earlier
rounds only. Everything else is as in search.py: the form of Shu and Osher
with the coefficient r, rows drawn as normalised squares, so that the weights
cannot be negative and only the order is left to solve.

    python rounds_search.py p most r starts seed n1 n2 ...   # n_k stages in the round k; n1 is 1
    python rounds_search.py p most 0 starts seed n1 n2 ...   # r = 0: look for the longest step

most = 0: every tree (any right hand side); most = 2: a quadratic one.
All the starts of one call are tried; a method that is found is kept in a file.
"""
import sys

import numpy as np

from trees import density, trees


class Conditions:
    """The order conditions, for many methods at once."""

    def __init__(self, order, most):
        by = trees(order, most)
        self.index, self.kids, self.wanted = {}, [], []
        for n in range(1, order + 1):
            for t in by[n]:
                self.wanted.append((self.add(t), float(density(t))))

    def add(self, t):
        if t not in self.index:
            ks = [self.add(k) for k in t]
            self.index[t] = len(self.kids)
            self.kids.append(ks)
        return self.index[t]

    def __call__(self, A, b):
        stages = []
        for ks in self.kids:
            u = np.ones(b.shape)
            for k in ks:
                u = u * (A @ stages[k][..., None])[..., 0]
            stages.append(u)
        return np.stack([g * (b * stages[i]).sum(-1) - 1.0 for i, g in self.wanted], axis=-1)


class Shape:
    def __init__(self, rounds):
        if rounds[0] != 1:
            raise ValueError("the first round has one stage, the gas as it is")
        self.rounds = list(rounds)
        self.s = s = sum(rounds)
        of = np.repeat(np.arange(len(rounds)), rounds)
        self.rows, at = [], 0
        for i in range(1, s + 1):
            cols = [j for j in range(s) if i == s or of[j] < of[i]]
            self.rows.append((i, cols, at))
            at += len(cols) + 1
        self.n = at

    def butcher(self, x, r):
        m, s = x.shape[0], self.s
        P = np.zeros((m, s + 1, s + 1))
        v = np.zeros((m, s + 1))
        v[:, 0] = 1.0
        for i, cols, at in self.rows:
            w = x[:, at:at + len(cols) + 1] ** 2
            w = w / w.sum(1, keepdims=True)
            v[:, i] = w[:, 0]
            P[:, i, cols] = w[:, 1:]
        K = np.linalg.solve(np.eye(s + 1) - P, P) / r
        return K[:, :s, :s], K[:, s, :s], P, v

    def start(self, rng):
        x = rng.normal(size=self.n) * 10.0 ** rng.uniform(-1.5, 0.3)
        for i, cols, at in self.rows:
            x[at] = rng.normal()
        return x


def solve(fun, x, turns=600, enough=1e-26, patient=0.9):
    r = fun(x[None])[0]
    cost = r @ r
    damp, n = 1e-2, len(x)
    eye = np.eye(n)
    before = cost
    for turn in range(turns):
        if cost < enough:
            break
        if turn % 40 == 39:
            if cost > patient * before and cost > 1e-10:
                break  # it has stopped falling: a place that is not a method
            before = cost
        h = 1e-7 * np.maximum(1.0, np.abs(x))
        J = ((fun(x[None] + np.diag(h)) - r) / h[:, None]).T
        moved = False
        while damp < 1e14:
            step = np.linalg.lstsq(np.vstack([J, np.sqrt(damp) * eye]), np.concatenate([-r, np.zeros(n)]), rcond=None)[0]
            r2 = fun((x + step)[None])[0]
            cost2 = r2 @ r2
            if np.isfinite(cost2) and cost2 < cost:
                x, r, cost = x + step, r2, cost2
                damp = max(damp / 5.0, 1e-14)
                moved = True
                break
            damp *= 4.0
        if not moved:
            break
    return x, cost


def look(shape, conds, r, starts, seed=0, begin=None):
    """`conds` are the conditions of rising orders, the wanted one last. A start
    is first made a method of the lower orders, one after the other: a method
    of the order p is one of the order p - 1 too, and from there it is near."""
    rng = np.random.default_rng(seed)
    top = lambda x: conds[-1](*shape.butcher(x, r)[:2])
    best, costs = (np.inf, None), []
    for k in range(starts):
        if begin is not None and k == 0:
            x, cost = solve(top, begin.copy())
        else:
            x = shape.start(rng)
            for cond in conds:
                x, cost = solve(lambda y: cond(*shape.butcher(y, r)[:2]), x)
                if cost >= 1e-24:
                    break
            if cond is not conds[-1]:
                r_ = top(x[None])[0]
                cost = max(r_ @ r_, 1e-20)
        costs.append(cost)
        if cost < best[0]:
            best = (cost, x)
        if cost < 1e-24:
            break
    return best, np.sqrt(np.array(costs))


def longest(shape, conds, starts, seed, top=3.0):
    high, r = None, top
    while r > 0.01:
        (cost, x), _ = look(shape, conds, r, starts, seed)
        if cost < 1e-24:
            break
        high, r = r, 0.7 * r
    else:
        return 0.0, None
    if high is None:
        return r, x
    low, keep = r, x
    while high - low > 1e-4:
        mid = 0.5 * (low + high)
        (cost, x), _ = look(shape, conds, mid, starts, seed, begin=keep)
        if cost < 1e-24:
            low, keep = mid, x
        else:
            high = mid
    return low, keep


if __name__ == "__main__":
    p, most, r, starts, seed = int(sys.argv[1]), int(sys.argv[2]) or None, float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    shape = Shape([int(a) for a in sys.argv[6:]])
    conds = [Conditions(q, most) for q in range(min(3, p), p + 1)]
    cond = conds[-1]
    word = "order %d, %s, %d rounds of %s stages (%d in all), %d conditions, %d free" % (
        p, "quadratic" if most == 2 else "general", len(shape.rounds), "+".join(map(str, shape.rounds)), shape.s, len(cond.wanted), shape.n - shape.s)
    name = "rounds-%d-%s-%s.npy" % (p, most, "_".join(map(str, shape.rounds)))
    if r > 0:
        (cost, x), costs = look(shape, conds, r, starts, seed)
        print("%s; step %.3f: %d starts, least residual %.2e, median %.2e, FOUND: %s" % (word, r, len(costs), costs.min(), np.median(costs), cost < 1e-24), flush=True)
        # a near miss is kept as well, for polish.py to work on
        np.save(name if cost < 1e-24 else "near-" + name[7:], np.concatenate([[r], x]))
    else:
        r, x = longest(shape, conds, starts, seed)
        print("%s; longest step found %.4f" % (word, r), flush=True)
        if x is not None:
            np.save(name, np.concatenate([[r], x]))
