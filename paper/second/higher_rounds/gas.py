"""The schemes of histories.py in a gas, with no noise and no toy equation.

For Maxwell molecules that scatter evenly two moments close on themselves
(paper/moments.py): a collision leaves both partners with the stress
S = (S1 + S2) / 4 and with D = (D1 + D2 - S1 S2) / 3, where D is what the
fourth moment of the speed is over its value at equilibrium. So the stress and
D of every history follow from those of its two partners, and a scheme leaves
the sum of its shares times them. The equation itself gives dS/dt = -S/2 and
dD/dt = -(D + S S)/3.

Printed for each scheme: the error of the stress and of D after two mean
collision times, as a share of that of H-DSMC with as many rounds.

Checks that can fail: H-DSMC by histories against paper/moments.py (by
groups and a layout of a billion particles); Heun's rounds as a Runge-Kutta
method on the two equations against the same module's rounds.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import moments  # noqa: E402
from histories import Histories, longest, rk  # noqa: E402

TIME, FOURTH, SQUARE = 2.0, 1.0, 1.0


def by_histories(H, shares, n):
    c, s, d = shares(TIME / n), 1.0, FOURTH
    for _ in range(n):
        S, D = np.zeros(H.n), np.zeros(H.n)
        S[0], D[0] = s, d
        for t in range(1, H.n):
            a, b = H.left[t], H.right[t]
            S[t] = (S[a] + S[b]) / 4.0
            D[t] = (D[a] + D[b] - S[a] * S[b] * SQUARE) / 3.0
        s, d = c @ S, c @ D
    return s, d


def by_runge_kutta(A, b, n):
    F = lambda y: np.array([-y[0] / 2.0, -(y[1] + SQUARE * y[0] ** 2) / 3.0])
    y, h = np.array([1.0, FOURTH]), TIME / n
    for _ in range(n):
        ks = []
        for i in range(len(b)):
            ks.append(F(y + h * sum(A[i, j] * ks[j] for j in range(i) if A[i, j] != 0.0)))
        y = y + h * sum(b[i] * ks[i] for i in range(len(b)))
    return y


def off(pair):
    return abs(pair[0] - math.exp(-TIME / 2.0)), abs(pair[1] - moments.exact(TIME, FOURTH, SQUARE))


if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    heun = (np.array([[0, 0], [1., 0]]), np.array([.5, .5]))
    print("check, Heun's rounds: this program %.10f %.10f, paper/moments.py %.10f %.10f" % (*by_runge_kutta(*heun, 8), *moments.left("stages-2", TIME / 8, 8, FOURTH, SQUARE)))
    known = {2: [("Runge-Kutta rounds (Heun)", *heun)],
             3: [("Runge-Kutta rounds (Shu, Osher)", np.array([[0, 0, 0], [1., 0, 0], [.25, .25, 0]]), np.array([1, 1, 4]) / 6.0)],
             4: [("Runge-Kutta rounds, 4 stages", *rk("rounds-4-2-1_1_1_1.npy")[:2])],
             5: [("Runge-Kutta rounds, 6 stages", *rk("rounds-5-2-1_1_1_1_2.npy")[:2]), ("Runge-Kutta rounds, 9 stages", *rk("rounds-5-2-1_2_2_2_2.npy")[:2])],
             6: [("Runge-Kutta rounds, 9 stages", *rk("rounds-6-2-1_1_1_2_2_2.npy")[:2]), ("Runge-Kutta rounds, 16 stages", *rk("rounds-6-2-1_3_3_3_3_3.npy")[:2])]}
    for R in range(2, 7):
        H = Histories(R) if R <= top else None
        print("\n%d rounds, the order %d" % (R, R))
        for n in (8, 16):
            z = TIME / n
            base = off(moments.left("hdsmc-%d" % R, z, n, FOURTH, SQUARE))
            line = "  step %.3f: H-DSMC is off by %.2e in the stress and %.2e in D" % (z, *base)
            if H:
                mine = off(by_histories(H, lambda z: H.hdsmc(R, z), n))
                line += " (by histories: %.2e and %.2e)" % mine
            print(line)
            rows = [(label, off(by_runge_kutta(A, b, n)), "") for label, A, b in known[R]]
            if H:
                extra = [("next order, rest to %s" % r, (lambda z, r=r: H.next_order(z, r))) for r in ("tall", "kin", "left")]
                extra += [("by depth, rest %s" % r, (lambda z, r=r: H.by_depth(z, r))) for r in ("left",)]
                if R == 4:
                    extra.append(("hybrid: H-DSMC 2 in Runge-Kutta", H.hybrid))
                rows += [(label, off(by_histories(H, f, n)), "step up to %.3f" % longest(f) if n == 8 else "") for label, f in extra]
            for label, (s, d), note in rows:
                print("     %-32s stress %6.2f of H-DSMC, D %6.2f of H-DSMC   %s" % (label, s / base[0], d / base[1], note))
