"""The derivation of Sections 3.1 and 3.2, step by step, on a small gas.

Run from paper/:  uv run python second/derivation_check.py

The gas has K velocities. A meeting is a table T[i, a, b]: the probability that
a particle of the velocity a comes out of a meeting with one of the velocity b
with the velocity i. From it G(g, h) is made as Equation (5) makes it, the mean
of the two ways to name the partners. This G has the three properties that the
derivation uses and no other: it is linear in each argument and symmetric, it
is nonnegative, and it keeps the number of the particles.

Every check stops with an error if it fails. Each step has a control beside it,
a version with one thing wrong that must fail.
"""

import math
from fractions import Fraction

import numpy as np

K = 12                 # more velocities than groups, or the groups could not be independent (see the check of their rank)
EXACT = 1e-12          # for identities that hold but for the rounding
random = np.random.default_rng(20261219)


def check(name, ok, shown):
    print(("ok    " if ok else "FAILS ") + name + ": " + shown)
    if not ok:
        raise SystemExit("a check failed: " + name)


def far(a, b):
    return float(np.abs(np.asarray(a) - np.asarray(b)).max())


T = random.random((K, K, K))
T /= T.sum(axis=0)


def G(g, h):
    return 0.5 * (np.einsum("iab,a,b->i", T, g, h) + np.einsum("iab,a,b->i", T, h, g))


def one_sided(g, h):
    """Not symmetric: the control for the step that uses the symmetry."""
    return np.einsum("iab,a,b->i", T, g, h)


def distribution():
    f = random.random(K)
    return f / f.sum()


def groups(f, last, meet=G):
    """Equation (groups): the group j + 1 is the mean of G(f_l, f_{j-l}) over l = 0, ..., j."""
    out = [f]
    for j in range(last):
        out.append(sum(meet(out[l], out[j - l]) for l in range(j + 1)) / (j + 1))
    return out


def derivative(f):
    return G(f, f) - f


def solve(f, time, steps=2000):
    """The solution of the collision equation, by the classical Runge-Kutta rule with small steps."""
    h = time / steps
    for _ in range(steps):
        a = derivative(f)
        b = derivative(f + 0.5 * h * a)
        c = derivative(f + 0.5 * h * b)
        d = derivative(f + h * c)
        f = f + h * (a + 2 * b + 2 * c + d) / 6
    return f


def series(f, last):
    """The Taylor series of the solution, f(tau) = sum of a_k tau^k, from the equation alone:
    (k + 1) a_{k+1} = sum of G(a_i, a_{k-i}) - a_k. No groups are used."""
    a = [f]
    for k in range(last):
        a.append((sum(G(a[i], a[k - i]) for i in range(k + 1)) - a[k]) / (k + 1))
    return a


f0 = distribution()
f = groups(f0, 9)
f1, f2, f3, f4 = f[1], f[2], f[3], f[4]

# 0. The three properties of G.
g, h, k = distribution(), distribution(), distribution()
check("G is linear in each argument", far(G(0.3 * g + 0.7 * h, k), 0.3 * G(g, k) + 0.7 * G(h, k)) < EXACT, "%.1e" % far(G(0.3 * g + 0.7 * h, k), 0.3 * G(g, k) + 0.7 * G(h, k)))
check("G is symmetric", far(G(g, h), G(h, g)) < EXACT, "%.1e" % far(G(g, h), G(h, g)))
check("G of two distributions is a distribution", G(g, h).min() >= 0 and abs(G(g, h).sum() - 1) < EXACT, "least %.3f, sum %.12f" % (G(g, h).min(), G(g, h).sum()))
check("control: the one-sided G is not symmetric", far(one_sided(g, h), one_sided(h, g)) > 1e-3, "%.3f" % far(one_sided(g, h), one_sided(h, g)))

# 1. The first derivative is the equation: f_1 - f_0.
first = f1 - f0
slope = (solve(f0, 1e-3, 20) - solve(f0, -1e-3, 20)) / 2e-3
check("the slope of the solution at the start is f_1 - f_0", far(slope, first) < 1e-6, "%.1e" % far(slope, first))
check("control: it is not twice that", far(slope, 2 * first) > 1e-3, "%.3f" % far(slope, 2 * first))

# 2. The second derivative: the derivative of G(f, f).
two_parts = G(first, f0) + G(f0, first)
check("the two parts of the derivative of G(f, f) are equal (the symmetry, used on the derivative)", far(G(first, f0), G(f0, first)) < EXACT, "%.1e" % far(G(first, f0), G(f0, first)))
check("the derivative of G(f, f) is 2 (f_2 - f_1), with f_2 = G(f_1, f_0)", far(two_parts, 2 * (f2 - f1)) < EXACT, "%.1e" % far(two_parts, 2 * (f2 - f1)))
bad = 2 * one_sided(first, f0)
check("control: without the symmetry twice the first part is not the derivative", far(one_sided(first, f0) + one_sided(f0, first), bad) > 1e-3, "%.3f" % far(one_sided(first, f0) + one_sided(f0, first), bad))
ahead, behind = solve(f0, 1e-3, 20), solve(f0, -1e-3, 20)
slope = (G(ahead, ahead) - G(behind, behind)) / 2e-3
check("it is the slope of G(f, f) along the solution", far(slope, 2 * (f2 - f1)) < 1e-6, "%.1e" % far(slope, 2 * (f2 - f1)))
check("control: the slope is not f_2 - f_1, without the factor 2", far(slope, f2 - f1) > 1e-3, "%.3f" % far(slope, f2 - f1))
second = 2 * (f2 - f1) - (f1 - f0)
check("the second derivative is 2 f_2 - 3 f_1 + f_0", far(second, 2 * f2 - 3 * f1 + f0) < EXACT, "%.1e" % far(second, 2 * f2 - 3 * f1 + f0))

# 3. The third derivative: the derivative of f_2 = G(f_1, f_0).
slope_of_f2 = G(2 * (f2 - f1), f0) + G(f1, f1 - f0)
by_hand = (2 * G(f2, f0) + G(f1, f1)) / 3
check("f_3 of the text is the group 3 of the general rule", far(by_hand, f3) < EXACT, "%.1e" % far(by_hand, f3))
check("the derivative of f_2 is 3 (f_3 - f_2)", far(slope_of_f2, 3 * (f3 - f2)) < EXACT, "%.1e" % far(slope_of_f2, 3 * (f3 - f2)))
even = (G(f2, f0) + G(f1, f1)) / 2
check("control: with the two kinds of meeting as likely as each other it is not", far(slope_of_f2, 3 * (even - f2)) > 1e-4, "%.4f" % far(slope_of_f2, 3 * (even - f2)))
check("f_4 is half of G(f_3, f_0) + G(f_2, f_1)", far(f4, 0.5 * (G(f3, f0) + G(f2, f1))) < EXACT, "%.1e" % far(f4, 0.5 * (G(f3, f0) + G(f2, f1))))
check("every group is a distribution", all(x.min() >= 0 and abs(x.sum() - 1) < EXACT for x in f), "the groups 0 to 9")

# 4. The ladder, for every group up to the eighth: by the product rule alone, and along the solution.
D = [first]
for j in range(1, 9):
    D.append(sum(G(D[l], f[j - 1 - l]) + G(f[l], D[j - 1 - l]) for l in range(j)) / j)
worst = max(far(D[j], (j + 1) * (f[j + 1] - f[j])) for j in range(9))
check("the ladder: the derivative of the group j is (j + 1) (f_{j+1} - f_j), j = 0 to 8", worst < EXACT, "%.1e" % worst)
wrong = min(far(D[j], j * (f[j + 1] - f[j])) for j in range(1, 9))
check("control: it is not j (f_{j+1} - f_j)", wrong > 1e-5, "%.1e at the least" % wrong)
ahead, behind = groups(solve(f0, 1e-3, 20), 6), groups(solve(f0, -1e-3, 20), 6)
worst = max(far((ahead[j] - behind[j]) / 2e-3, (j + 1) * (f[j + 1] - f[j])) for j in range(6))
check("the ladder is the slope of the groups along the solution, j = 0 to 5", worst < 1e-5, "%.1e" % worst)

# 5. Every derivative of f in groups.
def factors(last, loss=lambda j: j + 1):
    """c[k][j], by the step from one derivative to the next."""
    c = [[1]]
    for k in range(last):
        c.append([(j * c[k][j - 1] if j >= 1 else 0) - (loss(j) * c[k][j] if j <= k else 0) for j in range(k + 2)])
    return c


c = factors(24)
check("the factors of the first three derivatives", c[1] == [-1, 1] and c[2] == [1, -3, 2] and c[3] == [-1, 7, -12, 6], "%s, %s, %s" % (c[1], c[2], c[3]))
check("the example of the step: c_32 = 2 c_21 - 3 c_22 = -12", 2 * c[2][1] - 3 * c[2][2] == -12 == c[3][2], "%d" % c[3][2])
third = 2 * 3 * (f3 - f2) - 3 * 2 * (f2 - f1) + (f1 - f0)
check("the third derivative is 6 f_3 - 12 f_2 + 7 f_1 - f_0", far(third, 6 * f3 - 12 * f2 + 7 * f1 - f0) < EXACT, "%.1e" % far(third, 6 * f3 - 12 * f2 + 7 * f1 - f0))
rank = int((np.linalg.svd(np.array(f[:9]), compute_uv=False) > 1e-12).sum())
check("the groups 0 to 8 are independent, so a sum of them pins its factors", rank == 9, "the rank %d of 9, with %d velocities" % (rank, K))
a = series(f0, 8)
worst = max(far(math.factorial(k) * a[k], sum(c[k][j] * f[j] for j in range(k + 1))) / math.factorial(k) for k in range(9))
check("the derivatives of the solution, from the equation alone, are these sums of groups, k = 0 to 8", worst < EXACT, "%.1e" % worst)
bad = factors(8, loss=lambda j: j)
wrong = min(far(math.factorial(k) * a[k], sum(bad[k][j] * f[j] for j in range(k + 1))) / math.factorial(k) for k in range(2, 9))
check("control: with a loss of j times its own they are not", wrong > 1e-6, "%.1e at the least" % wrong)
moved = list(c[8])
moved[3], moved[4] = moved[3] + 1, moved[4] - 1
off = far(math.factorial(8) * a[8], sum(moved[j] * f[j] for j in range(9))) / math.factorial(8)
check("control: one unit moved between two groups of the eighth derivative is seen", off > 1000 * EXACT, "%.1e" % off)


def stirling(n, k):
    table = [[0] * (k + 1) for _ in range(n + 1)]
    table[0][0] = 1
    for i in range(1, n + 1):
        for j in range(1, min(i, k) + 1):
            table[i][j] = j * table[i - 1][j] + table[i - 1][j - 1]
    return table[n][k]


same = all(c[k][j] == (-1) ** k * sum((-1) ** i * math.comb(j, i) * (i + 1) ** k for i in range(j + 1)) == (-1) ** (k - j) * math.factorial(j) * stirling(k + 1, j + 1)
           for k in range(25) for j in range(k + 1))
check("both closed forms of the factors, in whole numbers, k = 0 to 24", same, "%d factors" % (25 * 26 // 2))
check("the factors of a derivative add up to nothing", all(sum(c[k]) == 0 for k in range(1, 25)), "k = 1 to 24")


# 6. The step: the Taylor series, collected by groups.
def share(order, group, zeta):
    return sum(Fraction(c[k][group], math.factorial(k)) * zeta ** k for k in range(group, order + 1))


def step(order, zeta, shares=None):
    shares = shares or [float(share(order, j, Fraction(zeta))) for j in range(order + 1)]
    return sum(s * f[j] for j, s in enumerate(shares))


zeta = Fraction(3, 10)
taylor = f0 + float(zeta) * first + float(zeta) ** 2 / 2 * second
check("the step of the order 2: the Taylor series is the sum over the groups", far(taylor, step(2, 0.3)) < EXACT, "%.1e" % far(taylor, step(2, 0.3)))
shares = [share(2, j, zeta) for j in range(3)]
check("its shares are 1 - z + z^2/2, z - 3 z^2/2 and z^2", shares == [1 - zeta + zeta ** 2 / 2, zeta - Fraction(3, 2) * zeta ** 2, zeta ** 2], "at 0.3: %s" % ", ".join(str(s) for s in shares))
check("at 0.3 they are 74.5%, 16.5% and 9.0%, and add up to one", [float(s) for s in shares] == [0.745, 0.165, 0.09] and sum(shares) == 1, "of 1000 particles: %s" % ", ".join("%g" % (1000 * s) for s in shares))
check("Nanbu's scheme at 0.3: 700 and 300", [1000 * share(1, j, zeta) for j in range(2)] == [700, 300], "%s" % [int(1000 * share(1, j, zeta)) for j in range(2)])
check("e^(-0.3) of 1000 particles is 740.8", round(1000 * math.exp(-0.3), 1) == 740.8, "%.2f" % (1000 * math.exp(-0.3)))
# The order 3, written out beside the order 2 in the same equation.
taylor = f0 + float(zeta) * first + float(zeta) ** 2 / 2 * second + float(zeta) ** 3 / 6 * third
check("the step of the order 3: the Taylor series is the sum over the groups", far(taylor, step(3, 0.3)) < EXACT, "%.1e" % far(taylor, step(3, 0.3)))
written = [1 - zeta + zeta ** 2 / 2 - zeta ** 3 / 6, zeta - Fraction(3, 2) * zeta ** 2 + Fraction(7, 6) * zeta ** 3, zeta ** 2 - 2 * zeta ** 3, zeta ** 3]
third_shares = [share(3, j, zeta) for j in range(4)]
check("its shares are 1 - z + z^2/2 - z^3/6, z - 3 z^2/2 + 7 z^3/6, z^2 - 2 z^3 and z^3", third_shares == written and sum(written) == 1, "at 0.3: %s" % ", ".join(str(s) for s in third_shares))
check("the order 3 leaves 740.5 of 1000 untouched at 0.3", 1000 * third_shares[0] == Fraction(1481, 2), "%.1f" % float(1000 * third_shares[0]))
spoilt_third = [written[0], zeta - Fraction(3, 2) * zeta ** 2 + zeta ** 3, written[2], written[3]]
check("control: with z^3 in the place of 7 z^3/6 the shares do not add up to one, and the step is not the Taylor series",
      sum(spoilt_third) != 1 and far(taylor, step(3, 0.3, [float(s) for s in spoilt_third])) > 1e-4, "sum %s, off by %.1e" % (sum(spoilt_third), far(taylor, step(3, 0.3, [float(s) for s in spoilt_third]))))

pairs_2 = 1000 * zeta ** 2 / 2
pairs_1 = (1000 * shares[1] + pairs_2) / 2
check("the rounds of Section 3.4 leave these numbers: 105 pairs, then 45", (pairs_1, pairs_2) == (105, 45) and 1000 - 2 * pairs_1 - pairs_2 == 745 and 2 * pairs_1 - pairs_2 == 165 and 2 * pairs_2 == 90,
      "%s and %s pairs" % (pairs_1, pairs_2))
once_themselves, in_group_1 = (2 * pairs_1 - pairs_2) + pairs_2, 1000 * shares[1]
check("of the 1000, 210 have met once themselves, more than the 165 of the group 1, and 45 twice", once_themselves == 210 > in_group_1 == 165 and pairs_2 == 45,
      "%s once, %s in the group 1, %s twice" % (once_themselves, in_group_1, pairs_2))
check("the shares add up to one at every order", all(sum(share(m, j, Fraction(1, 7)) for j in range(m + 1)) == 1 for m in range(1, 13)), "orders 1 to 12, at 1/7")

check("control: with a pair too few in the first round, 104, they are not left", 1000 - 2 * 104 - pairs_2 != 745, "%s" % (1000 - 2 * 104 - pairs_2))

# 7. What the order is worth: halving the step divides the error of the order m by 2^(m+1).
def error(order, zeta, shares=None):
    return far(step(order, zeta, shares), solve(f0, zeta))


for order in (1, 2, 3):
    ratio = error(order, 0.2) / error(order, 0.1)
    check("the order %d: half the step, the error falls by about %d" % (order, 2 ** (order + 1)), 0.8 * 2 ** (order + 1) < ratio < 1.25 * 2 ** (order + 1), "%.2f" % ratio)


def spoilt(zeta):
    """The share of the group 1 with the factor 1 in the place of 3/2; what is missing goes to the group 0."""
    return [1 - zeta, zeta - zeta ** 2, zeta ** 2]


ratio = error(2, 0.2, spoilt(0.2)) / error(2, 0.1, spoilt(0.1))
check("control: with z - z^2 for the group 1 the error falls by about 4 only", 3.0 < ratio < 5.0, "%.2f" % ratio)
weights = [math.exp(-0.3) * (1 - math.exp(-0.3)) ** j for j in range(60)]
many = groups(f0, 59)
check("Wild's weights with all the groups are the solution", far(sum(w * x for w, x in zip(weights, many)), solve(f0, 0.3)) < 1e-10, "%.1e" % far(sum(w * x for w, x in zip(weights, many)), solve(f0, 0.3)))

print("all checks passed")
