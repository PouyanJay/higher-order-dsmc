"""Why Runge-Kutta rounds with nonnegative shares stop at the order 6 for a
quadratic equation: the parts of the argument that a program can check.

With c = A e, p = A (c c) and q = A (A c), three trees of the order 7 have
the weights b.(p p), b.(p q) and b.(q q), and each has at most two children
at a vertex, so a quadratic equation asks for all three. Their wanted values
1/63, 1/126 and 1/252 give  b.(p - 2 q)^2 = 1/63 - 4/126 + 4/252 = 0.
The rest of the argument is in plan.md; it uses only A >= 0 and b > 0.
"""
from fractions import Fraction

import numpy as np

from rounds_search import Shape
from trees import density, stage, trees

LEAF = ()
BUSH = (LEAF, LEAF)        # a vertex with two leaves: stage values c c
TALL = ((LEAF,),)          # a chain of three: stage values A c
T1, T2, T3 = (BUSH, BUSH), tuple(sorted((BUSH, TALL))), (TALL, TALL)

print("1. the three trees are of the order 7 and among those a quadratic equation asks for:",
      all(t in trees(7, 2)[7] for t in (T1, T2, T3)))
print("   their densities:", density(T1), density(T2), density(T3), "(wanted 63, 126, 252)")
total = Fraction(1, density(T1)) - 4 * Fraction(1, density(T2)) + 4 * Fraction(1, density(T3))
print("   1/63 - 4/126 + 4/252 =", total)
assert total == 0 and (density(T1), density(T2), density(T3)) == (63, 126, 252)

rng = np.random.default_rng(0)
worst = 0.0
for _ in range(200):
    s = int(rng.integers(3, 9))
    A = np.tril(rng.normal(size=(s, s)), -1)
    b = rng.normal(size=s)
    c = A @ np.ones(s)
    p, q = A @ (c * c), A @ (A @ c)
    left = b @ (p - 2 * q) ** 2
    right = b @ stage(T1, A) - 4 * (b @ stage(T2, A)) + 4 * (b @ stage(T3, A))
    worst = max(worst, abs(left - right) / (1 + abs(left)))
print("2. b.(p - 2q)^2 against the three tree weights, on 200 random methods: they differ by at most %.1e" % worst)
assert worst < 1e-10

print("3. the control, the known limit for any equation at the order 5: 1/20 - 1/10 + 1/(4*5) =",
      Fraction(1, 20) - Fraction(1, 10) + Fraction(1, 4) * Fraction(1, 5))
wide = [t for t in trees(5, None)[5] if t not in trees(5, 2)[5]]
print("   of its three trees, the two with a vertex of three or four children are not asked for by a quadratic equation:",
      ((LEAF, LEAF, (LEAF,)) in wide) and ((LEAF, LEAF, LEAF, LEAF) in wide), "; the third,", (((LEAF,), (LEAF,)) in trees(5, 2)[5]), "is")

print("4. the methods of the orders 5 and 6 that were found: the sum b.(p - 2q)^2, which the order 7 wants to be zero")
import glob
for name in sorted(glob.glob("rounds-[56]-2-*.npy")):
    data = np.load(name)
    shape = Shape([int(a) for a in name[:-4].split("-")[3].split("_")])
    A, b, P, v = (z[0] for z in shape.butcher(data[None, 1:], data[0]))
    c = A @ np.ones(len(b))
    d = c * c - 2 * A @ c
    print("   %-36s least b %.1e, least entry of A %.1e, sum %.2e" % (name, b.min(), A.min(), b @ (A @ d) ** 2))

print("5. are the conditions of the order 7 all needed by an equation like ours? The terms of the 23 trees, for a random")
print("   table B on 12 states that takes two distributions to a distribution, at 10 random distributions:")
rng = np.random.default_rng(3)
D = 12
B = rng.random((D, D, D)) ** 3
B = B + B.transpose(0, 2, 1)
B /= B.sum(0)
two = lambda g, h: np.einsum("ijk,j,k->i", B, g, h)


def term(t, f):
    """The elementary differential of the tree t for F(f) = B(f, f) - f."""
    if len(t) == 0:
        return two(f, f) - f
    if len(t) == 1:
        u = term(t[0], f)
        return 2 * two(f, u) - u
    return 2 * two(term(t[0], f), term(t[1], f))


points = rng.random((10, D)) ** 2
points /= points.sum(1, keepdims=True)
for order in (5, 6, 7):
    ts = trees(order, 2)[order]
    table = np.array([np.concatenate([term(t, f) for f in points]) for t in ts])
    table /= np.linalg.norm(table, axis=1, keepdims=True)
    sv = np.linalg.svd(table, compute_uv=False)
    print("   order %d: %d trees, rank %d, least singular value %.1e" % (order, len(ts), int((sv > 1e-9).sum()), sv.min()))
    if order == 7:
        assert int((sv > 1e-9).sum()) == len(ts)
