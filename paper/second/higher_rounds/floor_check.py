"""Checks for the statement that the order m takes at least m rounds.

In Maxwell molecules a meeting leaves the two partners with the stress
c (S1 + S2): c = (1 + t) / 4 if they scatter evenly and a share t of the
meetings are dummy collisions, and c = 1/2 - 3/8 sin^2(chi) with no dummy
collisions and the angle of scattering chi. So the stress of a history is a
polynomial s_T(c): 1 for a particle that has not met another, c (s_a + s_b)
for the pair of the histories a and b.

1. The rule itself, by colliding pairs of particles. Control: the rule with
   c = 1/4 whatever t is must be told apart from the right one.
2. The degree of s_T is the depth of T, the rounds that T needs.
3. The term z^m of the stress of the solution is (2c - 1)^m / m!. Can shares
   of any sign on the histories that fit in R rounds give it? Least squares on
   the coefficients: the rest must be zero for m <= R (it can be done) and
   above zero for m = R + 1 (it cannot be).
4. H-DSMC of the order m, by histories, leaves the Taylor polynomial of
   exp(-(1 - 2c) z) of the degree m, for several c and not only for 1/4.
5. The divided difference of the proof: the numbers mu_j make every power of
   c up to c^R vanish and give 1 for c^(R+1).
6. Why the statement asks for every share of dummy collisions: one round,
   (1 - a) f + a G(f, f) with a = 2 (1 - exp(-z/2)), leaves the exact stress
   with no dummy collisions, and a wrong one with a share of them. (Found by
   the separate reading of the proof.)
"""
from math import factorial

import numpy as np

from histories import Histories


def collide(rng, n, theta, chi=None):
    """Stress (xx part) of both partners after a meeting, over the sum of the two before."""
    v1 = rng.normal(size=(n, 3)) * np.array([1.6, 1.0, 0.7])
    v2 = rng.normal(size=(n, 3)) * np.array([0.8, 1.5, 1.1])
    stress = lambda v: (v[:, 0] ** 2 - (v ** 2).sum(1) / 3.0).mean()
    before = stress(v1) + stress(v2)
    centre, g = (v1 + v2) / 2.0, v1 - v2
    size = np.linalg.norm(g, axis=1, keepdims=True)
    if chi is None:
        e = rng.normal(size=(n, 3))
        e /= np.linalg.norm(e, axis=1, keepdims=True)
    else:
        along = g / size
        other = np.cross(along, rng.normal(size=(n, 3)))
        other /= np.linalg.norm(other, axis=1, keepdims=True)
        e = np.cos(chi) * along + np.sin(chi) * other
    real = rng.random(n) >= theta
    o1 = np.where(real[:, None], centre + size * e / 2.0, v1)
    o2 = np.where(real[:, None], centre - size * e / 2.0, v2)
    return (stress(o1) + stress(o2)) / 2.0 / before


def stresses(H):
    """Coefficients of s_T(c), lowest power first."""
    s = np.zeros((H.n, H.rounds + 2))
    s[0, 0] = 1.0
    for t in range(1, H.n):
        s[t, 1:] = (s[H.left[t]] + s[H.right[t]])[:-1]
    return s


if __name__ == "__main__":
    rng = np.random.default_rng(11)
    print("1. the rule, with 4 million pairs (the scatter is about 0.001)")
    for theta in (0.0, 0.3, 0.6):
        found = collide(rng, 4_000_000, theta)
        print("   dummy collisions %.1f: measured c = %.4f, the rule (1 + t)/4 = %.4f, the wrong rule 1/4 = 0.2500" % (theta, found, (1 + theta) / 4))
    for chi in (0.5, 1.2, np.pi / 2, 2.4):
        print("   angle %.2f: measured c = %.4f, the rule 1/2 - 3/8 sin^2 = %.4f" % (chi, collide(rng, 4_000_000, 0.0, chi), 0.5 - 0.375 * np.sin(chi) ** 2))

    print("2 and 3. what the histories of R rounds can give")
    for R in range(1, 6):
        H = Histories(R)
        s = stresses(H)
        degree = np.array([np.nonzero(row)[0].max() for row in s])
        assert (degree == H.depth).all()
        rests = []
        for m in range(1, R + 2):
            want = np.zeros(R + 2)
            for i in range(m + 1):   # (2c - 1)^m / m!
                want[i] = factorial(m) / (factorial(i) * factorial(m - i)) * 2.0 ** i * (-1.0) ** (m - i) / factorial(m)
            x = np.linalg.lstsq(s.T, want, rcond=None)[0]
            rests.append(np.abs(s.T @ x - want).max())
        print("   %d rounds, %4d histories, degree of each = its depth: yes. Rest for the orders 1 to %d: %s" % (
            R, H.n, R + 1, " ".join("%.1e" % r for r in rests)))
        assert max(rests[:-1]) < 1e-9 and rests[-1] > 1e-4

    print("4. H-DSMC by histories against the Taylor polynomial, largest difference over c = 0.25, 0.31, 0.4, 0.49 and z = 0.2")
    for m in range(1, 6):
        H = Histories(m)
        s, shares, worst = stresses(H), H.hdsmc(m, 0.2), 0.0
        for c in (0.25, 0.31, 0.4, 0.49):
            left = shares @ (s @ c ** np.arange(s.shape[1]))
            taylor = sum((-(1 - 2 * c) * 0.2) ** k / factorial(k) for k in range(m + 1))
            worst = max(worst, abs(left - taylor))
        print("   order %d: %.1e" % (m, worst))
        assert worst < 1e-13

    print("5. the divided difference")
    for R in range(1, 6):
        c = np.linspace(0.26, 0.48, R + 2)
        mu = np.array([1.0 / np.prod([c[j] - c[i] for i in range(R + 2) if i != j]) for j in range(R + 2)])
        low = max(abs(mu @ c ** k) for k in range(R + 1))
        scale = np.abs(mu).max()
        print("   R = %d: powers up to c^R give %.1e of the largest mu, c^(R+1) gives %.10f" % (R, low / scale, mu @ c ** (R + 1)))
        assert low / scale < 1e-9 and abs(mu @ c ** (R + 1) - 1.0) < 1e-6

    print("6. one round with shares made for one gas")
    for z in (0.5, 0.1):
        a = 2.0 * (1.0 - np.exp(-z / 2.0))
        off = [(1.0 - a) + a * 2.0 * (1 + t) / 4.0 - np.exp(-(1.0 - 2.0 * (1 + t) / 4.0) * z) for t in (0.0, 0.5)]
        print("   z = %.1f: its stress is off by %.2e with no dummy collisions and by %.2e with a share of 0.5" % (z, *off))
        assert abs(off[0]) < 1e-15 and abs(off[1]) > 1e-4
