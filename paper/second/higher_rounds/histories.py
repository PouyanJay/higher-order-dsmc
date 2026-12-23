"""Every scheme of the kind, written as shares of collision histories.

A history is a tree: a particle that has not collided is the leaf, and a
particle that has just collided carries the pair of the histories of the two
partners. A history of the depth d needs d rounds. Wild's sum gives the exact
share of every history, e^-z (1 - e^-z)^k p_T for a history T of k collisions.

Three schemes are compared with H-DSMC and the Runge-Kutta rounds, on the test
equation of verify_rounds.py (12 states; it is not a gas of particles):

  hybrid   H-DSMC of the order 2 used inside a Runge-Kutta step: the method of
           two stages and the order 4 that uses the second derivative. Its
           first stage is H-DSMC of the order 2 over half a step. 4 rounds.
  by depth Wild's exact shares for every history that fits in R rounds. What is
           left (histories that are too deep) is either left with the
           particles that did not collide ("left") or spread over all ("spread").
  next     shares right to the order R + 1 for every history that fits in R
           rounds. One history of R + 1 collisions does not fit (the tall one,
           each collision with a fresh particle); its share goes to the tall
           history of R collisions ("tall"), to its kin of R + 1 collisions
           ("kin") or to the particles that did not collide ("left").

Checks that can fail: the shares p_T of the histories of k collisions add up to
one; H-DSMC written by histories equals H-DSMC written by Wild's groups, and
makes z/2 collisions for each particle; the hybrid must show the order 4.
"""
import sys
from fractions import Fraction

import numpy as np

import hdsmc_orders
from rounds_search import Shape
from verify_rounds import B, TRUTH, run, start


class Histories:
    def __init__(self, rounds):
        self.left, self.right, self.depth, self.k, self.p, self.of = [-1], [-1], [0], [0], [1.0], {}
        for d in range(1, rounds + 1):
            n = len(self.left)
            for a in range(n):
                for b in range(a, n):
                    if max(self.depth[a], self.depth[b]) == d - 1:
                        k = self.k[a] + self.k[b] + 1
                        self.of[(a, b)] = len(self.left)
                        self.left.append(a); self.right.append(b); self.depth.append(d); self.k.append(k)
                        self.p.append((1 if a == b else 2) / k * self.p[a] * self.p[b])
        self.k, self.p, self.depth = np.array(self.k), np.array(self.p), np.array(self.depth)
        self.n, self.rounds = len(self.left), rounds
        for j in range(rounds + 1):
            assert abs(self.p[self.k == j].sum() - 1.0) < 1e-12

    def gases(self, f):
        out = np.zeros((self.n, len(f)))
        out[0] = f
        for t in range(1, self.n):
            out[t] = np.einsum("ijk,j,k->i", B, out[self.left[t]], out[self.right[t]])
        return out

    def exact(self, z):
        return np.exp(-z) * (1.0 - np.exp(-z)) ** self.k * self.p

    def hdsmc(self, m, z):
        a = hdsmc_orders.shares(m)
        c = np.zeros(self.n)
        for j in range(m + 1):
            c[self.k == j] = hdsmc_orders.value(a[j], Fraction(z).limit_denominator(10 ** 6)) * self.p[self.k == j]
        return c

    def collide(self, x, y):
        """Shares of the histories of B(x, y), from the shares x and y."""
        out = np.zeros(self.n)
        for a in np.nonzero(x)[0]:
            for b in np.nonzero(y)[0]:
                out[self.of[(min(a, b), max(a, b))]] += x[a] * y[b]
        return out

    def hybrid(self, h):
        f, f1, f2 = (np.eye(self.n)[i] for i in (0, self.of[(0, 0)], self.of[(0, self.of[(0, 0)])]))
        y2 = (1 - h / 2 + h * h / 8) * f + (h / 2 - 3 * h * h / 8) * f1 + (h * h / 4) * f2   # H-DSMC, order 2, half a step
        b = self.collide(y2, y2)
        return ((1 - h + h * h / 6) * f + (h - h * h / 2) * f1 + (h * h / 3) * f2
                + (h * h / 3) * y2 - h * h * b + (2 * h * h / 3) * self.collide(y2, b))

    def by_depth(self, z, rest):
        c = self.exact(z)
        if rest == "left":
            c[0] += 1.0 - c.sum()
            return c
        return c / c.sum()

    def tall(self, k):
        t = 0
        for _ in range(k):
            t = self.of[(0, t)]
        return t

    def next_order(self, z, rest):
        """Shares right to the order R + 1 for every history that fits in R
        rounds. Only one history of R + 1 collisions does not fit, the tall
        one; its share z^(R+1) p goes to `rest`."""
        m = self.rounds
        a = hdsmc_orders.shares(m + 1)
        zf = Fraction(z).limit_denominator(10 ** 6)
        c = np.zeros(self.n)
        for j in range(m + 2):
            c[self.k == j] = hdsmc_orders.value(a[j], zf) * self.p[self.k == j]
        missing = 1.0 - c.sum()
        if rest == "left":
            c[0] += missing
        elif rest == "tall":
            c[self.tall(m)] += missing
        else:
            w = (self.k == m + 1) * self.p
            c += missing * w / w.sum()
        return c

    def pairs(self, c):
        """Collisions for each particle in a step, from the shares at its end."""
        made = c.copy()
        for t in np.argsort(-self.depth, kind="stable"):
            if t:
                a, b = self.left[t], self.right[t]
                made[a] += made[t] / 2; made[b] += made[t] / 2
        assert abs(made[0] - 1.0) < 1e-9
        return made[1:].sum() / 2


def error(H, shares, n):
    f, c = start.copy(), shares(2.0 / n)
    for _ in range(n):
        f = c @ H.gases(f)
    return np.abs(f - TRUTH).sum()


def slopes(H, shares, counts=(2, 4, 8, 16)):
    e = [error(H, shares, n) for n in counts]
    return " ".join("%.2f" % np.log2(e[i] / e[i + 1]) for i in range(len(e) - 1))


def longest(shares, top=3.0):
    h = 0.001
    while h < top and shares(h).min() > -1e-13:
        h += 0.001
    return h - 0.001


def rk(name):
    data = np.load(name)
    shape = Shape([int(a) for a in name[:-4].split("-")[3].split("_")])
    A, b, P, v = (z[0] for z in shape.butcher(data[None, 1:], data[0]))
    return A, b, data[0]


if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    known = {2: (np.array([[0, 0], [1., 0]]), np.array([.5, .5]), 1.0),
             3: (np.array([[0, 0, 0], [1., 0, 0], [.25, .25, 0]]), np.array([1, 1, 4]) / 6.0, 1.0),
             4: rk("rounds-4-2-1_1_1_1.npy"), 5: rk("rounds-5-2-1_2_2_2_2.npy")}
    for R in range(2, top + 1):
        H = Histories(R)
        # check: H-DSMC by histories is H-DSMC by Wild's groups
        a = hdsmc_orders.shares(R)
        direct = hdsmc_orders.step(start, Fraction(1, 4), a)
        assert np.abs(H.hdsmc(R, 0.25) @ H.gases(start) - direct).max() < 1e-13
        print("\n%d rounds: %d histories fit. H-DSMC makes %.4f of z/2 collisions (must be 1)" % (R, H.n, H.pairs(H.hdsmc(R, 0.25)) / 0.125))
        schemes = [("H-DSMC, order %d" % R, lambda z, R=R, H=H: H.hdsmc(R, z), "%.3f" % (2.0 / (R + 1)))]
        schemes += [("by depth, rest %s" % r, lambda z, r=r, H=H: H.by_depth(z, r), "any") for r in ("left", "spread")]
        schemes += [("next order, rest to %s" % r, lambda z, r=r, H=H: H.next_order(z, r), "%.3f" % longest(lambda z: H.next_order(z, r))) for r in ("left", "tall", "kin")]
        if R == 4:
            schemes.append(("hybrid: H-DSMC 2 in Runge-Kutta", H.hybrid, "%.3f" % longest(H.hybrid)))
        for n in (8, 16):
            z = 2.0 / n
            e0 = error(H, schemes[0][1], n)
            A, b, r = known[R]
            e = np.abs(run(A, b, n) - TRUTH).sum()
            print("  step %.3f" % z)
            print("     %-32s step up to %-5s | error %.2e = %.2f of H-DSMC" % ("Runge-Kutta rounds, order %d" % R, "%.3f" % r, e, e / e0))
            for label, shares, lim in schemes:
                c = shares(z)
                e = error(H, shares, n)
                print("     %-32s step up to %-5s | error %.2e = %.2f of H-DSMC | least share %.1e | collisions %.3f of z/2 | histories used %d" % (
                    label, lim, e, e / e0, c.min(), H.pairs(c) / (z / 2), (np.abs(c) > 1e-15).sum()))
        for label, shares, lim in schemes[1:]:
            print("  order read from the error, %s: %s" % (label, slopes(H, shares)))
