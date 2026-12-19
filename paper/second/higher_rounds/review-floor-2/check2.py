"""What the hypotheses 'one mean velocity' and 'equilibrium of the same mean velocity' are needed for."""
from fractions import Fraction as F
import random
import check as c  # runs the first file again; its output is not shown here

random.seed(11)
u = [F(1, 3), F(-2), F(5, 7)]
u2 = [F(1), F(0), F(0)]
for theta in (F(0), F(1, 2)):
    g, h = c.signed_gas(u), c.signed_gas(u2)
    out = c.gain(g, h, theta)
    um = out.m1
    gamma = (1 + theta) / 4
    A, Ag, Ah = out.stress(um), g.stress(u), h.stress(u2)
    ok = all(A[i][j] == gamma * (Ag[i][j] + Ah[i][j]) for i in range(3) for j in range(3))
    print(f"two mean velocities, theta {theta}: eq:passed-on about each one's own velocity holds? {ok}")
# a mix of f with a gas in equilibrium of another mean velocity
f = c.f
uf = f.m1
other = [uf[0] + 1, uf[1], uf[2]]
eq2 = c.Gas(F(1), other, [[other[i] * other[j] + (F(2) if i == j else 0) for j in range(3)] for i in range(3)])
m = c.mix([F(1, 2), F(1, 2)], [f, eq2])
A, Af = m.stress(m.m1), f.stress(uf)
print("mix of f and an equilibrium of another mean velocity: stress = half of A(f)?", all(A[i][j] == Af[i][j] / 2 for i in range(3) for j in range(3)))
m = c.mix([F(1, 2), F(1, 2)], [f, c.eq])
A = m.stress(m.m1)
print("mix of f and the equilibrium of its own mean velocity: stress = half of A(f)?", all(A[i][j] == Af[i][j] / 2 for i in range(3) for j in range(3)))
# one round with equilibrium can be exact at two shares of dummy collisions (so m+1 shares cannot be made m in general)
import numpy as np
z = 0.3
g1, g2 = 0.25, 0.35
e1, e2 = np.exp(-(1 - 2 * g1) * z), np.exp(-(1 - 2 * g2) * z)
beta = (e2 - e1) / (g2 - g1); alpha = e1 - beta * g1
print(f"one round with equilibrium, p = alpha + beta gamma exact at gamma {g1} and {g2}: alpha {alpha:.5f}, beta {beta:.5f}")
