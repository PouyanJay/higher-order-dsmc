"""Is there a Runge-Kutta method of s stages and order p whose step is a
mean of Euler steps with weights that are not negative, up to a step r?

A method in the form of Shu and Osher with the coefficient r:
    y_i = v_i u + sum_j P_ij (y_j + (h / r) F(y_j)),   P >= 0, v >= 0, rows add to one.
Every such P is a method that keeps its weights nonnegative for h <= r, and
every method with that property can be written so. The rows of P are drawn
as normalised squares, so the only thing left to solve is the order.

    python search.py s p most r starts [seed]

most = 0: every tree (any right hand side); most = 2: a quadratic one.
"""
import sys

import numpy as np

from trees import density, trees


class Conditions:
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
            u = np.ones(len(b))
            for k in ks:
                u = u * (A @ stages[k])
            stages.append(u)
        return np.array([g * (b @ stages[i]) - 1.0 for i, g in self.wanted])


def butcher(x, s, r):
    """The method of the squares x: A (s by s), b, and the matrix P with v."""
    P = np.zeros((s + 1, s + 1))
    v = np.zeros(s + 1)
    v[0] = 1.0
    at = 0
    for i in range(1, s + 1):
        w = x[at:at + i + 1] ** 2
        w = w / w.sum()
        v[i], P[i, :i] = w[0], w[1:]
        at += i + 1
    K = np.linalg.solve(np.eye(s + 1) - P, P) / r
    return K[:s, :s], K[s, :s], P, v


def solve(fun, x, turns=300, enough=1e-26):
    r = fun(x)
    cost = r @ r
    damp = 1e-2
    n = len(x)
    for _ in range(turns):
        if cost < enough:
            break
        J = np.empty((len(r), n))
        for k in range(n):
            y = x.copy()
            h = 1e-7 * max(1.0, abs(x[k]))
            y[k] += h
            J[:, k] = (fun(y) - r) / h
        moved = False
        while damp < 1e14:
            step = np.linalg.lstsq(np.vstack([J, np.sqrt(damp) * np.eye(n)]), np.concatenate([-r, np.zeros(n)]), rcond=None)[0]
            r2 = fun(x + step)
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


def look(s, p, most, r, starts, seed=0, begin=None, quiet=False):
    cond = Conditions(p, most)
    rng = np.random.default_rng(seed)
    n = s * (s + 3) // 2
    fun = lambda x: cond(*butcher(x, s, r)[:2])
    best = (np.inf, None)
    costs = []
    for k in range(starts):
        if begin is not None and k == 0:
            x = begin.copy()
        else:
            # starts of several sizes: a short step r wants small weights on the Euler steps
            x = rng.normal(size=n) * 10.0 ** rng.uniform(-1.5, 0.3)
            at = 0
            for i in range(1, s + 1):
                x[at] = rng.normal()
                at += i + 1
        x, cost = solve(fun, x)
        costs.append(cost)
        if cost < best[0]:
            best = (cost, x)
        if cost < 1e-24:
            break
    if not quiet:
        c = np.sqrt(np.array(costs))
        print("s=%d p=%d most=%s r=%.4f: %d conditions, %d free; starts %d, least residual %.2e, median %.2e, reached zero: %s" % (
            s, p, most, r, len(cond.wanted), s * (s + 1) // 2, len(costs), c.min(), np.median(c), best[0] < 1e-24))
    return best


def longest(s, p, most, starts, top=8.0, seed=0):
    """The longest r for which a method is found: down a ladder, then by halving."""
    high, r = None, top
    while r > 0.01:
        cost, x = look(s, p, most, r, starts, seed, quiet=True)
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
        cost, x = look(s, p, most, mid, starts, seed, begin=keep, quiet=True)
        if cost < 1e-24:
            low, keep = mid, x
        else:
            high = mid
    return low, keep


if __name__ == "__main__":
    s, p, most, r, starts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]) or None, float(sys.argv[4]), int(sys.argv[5])
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    if r > 0:
        look(s, p, most, r, starts, seed)
    else:
        r, x = longest(s, p, most, starts, seed=seed)
        print("s=%d p=%d most=%s: longest step found %.4f" % (s, p, most, r))
        if x is not None:
            np.save("found-%d-%d-%s.npy" % (s, p, most), np.concatenate([[r], x]))
