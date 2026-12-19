"""Exact checks (fractions) for the proposition "The fewest rounds".

A polynomial in gamma is a list of Fractions, lowest power first.
A polynomial in zeta whose coefficients are polynomials in gamma is a dict {power of zeta: poly in gamma}.
"""
from fractions import Fraction as F
from math import comb, factorial
import random


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(n)]


def pscale(a, c):
    return [c * x for x in a]


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def deg(a):
    return len(trim(a)) - 1


GAMMA = [F(0), F(1)]


def gain(pg, ph):
    """The rule A(G(g,h)) = gamma [A(g) + A(h)]."""
    return pmul(GAMMA, padd(pg, ph))


# 1. the groups of eq:groups, and their closed form (2 gamma)_j / j!
def groups(m):
    a = [[F(1)]]
    for j in range(m):
        s = [F(0)]
        for l in range(j + 1):
            s = padd(s, gain(a[l], a[j - l]))
        a.append(trim(pscale(s, F(1, j + 1))))
    return a


def pochhammer_poly(j):
    p = [F(1)]
    for i in range(j):
        p = pmul(p, [F(i), F(2)])        # (2 gamma + i)
    return trim(pscale(p, F(1, factorial(j))))


a = groups(8)
ok = all(a[j] == pochhammer_poly(j) for j in range(9))
print("1. A(f_j)/A(f) = (2 gamma)_j / j!  for j = 0..8:", ok)
print("   degrees in gamma:", [deg(x) for x in a])
print("   at gamma = 1/4:", [sum(c * F(1, 4) ** k for k, c in enumerate(x)) for x in a[:5]],
      " binom(2j,j)/4^j:", [F(comb(2 * j, j), 4 ** j) for j in range(5)])


# 2. H-DSMC: shares of eq:step, stress left = r_m((1 - 2 gamma) zeta), a polynomial of the degree m in gamma
def c(k, j):
    return (-1) ** k * sum((-1) ** i * comb(j, i) * (i + 1) ** k for i in range(j + 1))


def hdsmc(m):
    out = {}
    for j in range(m + 1):
        for k in range(j, m + 1):
            out[k] = padd(out.get(k, [F(0)]), pscale(a[j], F(c(k, j), factorial(k))))
    return {k: trim(v) for k, v in out.items()}


def target(m):
    """sum_{k<=m} (-(1-2 gamma) zeta)^k / k!"""
    out = {}
    p = [F(1)]
    for k in range(m + 1):
        out[k] = trim(pscale(p, F(1, factorial(k))))
        p = pmul(p, [F(-1), F(2)])
    return out


for m in range(1, 7):
    h = hdsmc(m)
    print(f"2. H-DSMC order {m}: stress left == r_m((1-2 gamma) zeta) exactly:", h == target(m),
          " degree in gamma:", max(deg(v) for v in h.values()))


# 3. Runge-Kutta rounds: a group is {power of zeta: poly in gamma}
def zadd(x, y, cx=F(1), cy=F(1)):
    out = {}
    for k, v in x.items():
        out[k] = padd(out.get(k, [F(0)]), pscale(v, cx))
    for k, v in y.items():
        out[k] = padd(out.get(k, [F(0)]), pscale(v, cy))
    return {k: trim(v) for k, v in out.items()}


def zshift(x):
    return {k + 1: v for k, v in x.items()}


def zgain(x, y):
    s = zadd(x, y)
    return {k: trim(pmul(GAMMA, v)) for k, v in s.items()}


def nanbu(x):
    """(1 - zeta) x + zeta G(x, x)"""
    g = zgain(x, x)
    out = zadd(x, zshift(x), F(1), F(-1))
    return zadd(out, zshift(g))


f0 = {0: [F(1)]}
heun = zadd(f0, nanbu(nanbu(f0)), F(1, 2), F(1, 2))
u2 = zadd(f0, nanbu(nanbu(f0)), F(3, 4), F(1, 4))
rk3 = zadd(f0, nanbu(u2), F(1, 3), F(2, 3))
for name, s, m in (("Heun", heun, 2), ("eq:stages", rk3, 3)):
    t = target(m)
    agree = all(trim(s.get(k, [F(0)])) == t[k] for k in range(m + 1))
    high = {k: v for k, v in s.items() if k > m and any(v)}
    print(f"3. {name}: agrees with exp up to zeta^{m}: {agree}; degree in gamma:",
          max(deg(v) for v in s.values()), "; terms beyond zeta^m:", sorted(high))


# 4. the divided difference
random.seed(1)
for K in range(0, 7):
    nodes = set()
    while len(nodes) < K + 2:
        nodes.add(F(random.randint(26, 49), 100))         # 1/4 <= gamma < 1/2
    g = sorted(nodes)
    w = []
    for j in range(K + 2):
        d = F(1)
        for i in range(K + 2):
            if i != j:
                d *= g[j] - g[i]
        w.append(1 / d)
    low = [sum(wj * gj ** k for wj, gj in zip(w, g)) for k in range(K + 1)]
    top = sum(wj * gj ** (K + 1) for wj, gj in zip(w, g))
    lowe = [sum(wj * (2 * gj - 1) ** k for wj, gj in zip(w, g)) for k in range(K + 1)]
    tope = sum(wj * (2 * gj - 1) ** (K + 1) for wj, gj in zip(w, g))
    print(f"4. K={K}: sum w g^k (k<=K) all zero: {all(x == 0 for x in low)}; k=K+1: {top};"
          f" sum w (2g-1)^k (k<=K) all zero: {all(x == 0 for x in lowe)}; k=K+1: {tope} (2^(K+1) = {2 ** (K + 1)})")


# 5. the example: (1-a) f + a G(f,f), a = 2 (1 - exp(-zeta/2)); stress left = 1 - a (1 - 2 gamma)
import math
print("5. the single round, stress left minus that of the solution, over zeta^2:")
for theta in (0.0, 0.2, 0.5, 0.8):
    gam = (1 + theta) / 4
    row = []
    for z in (0.4, 0.2, 0.1, 0.05, 0.025):
        aa = 2 * (1 - math.exp(-z / 2))
        row.append((1 - aa * (1 - 2 * gam) - math.exp(-(1 - 2 * gam) * z)) / z ** 2)
    print(f"   theta={theta}: " + " ".join(f"{x:+.6f}" for x in row) + f"   theta(1-theta)/8 = {theta * (1 - theta) / 8:.6f}")
print("   a <= 1 only up to zeta = 2 ln 2 =", 2 * math.log(2))
for z in (0.5, 1.0, 1.3, 1.5):
    print(f"   zeta={z}: a = {2 * (1 - math.exp(-z / 2)):.4f}")

# 6. the same example with another law of scattering (no dummy collisions): gamma = (1 + <P2>)/4
print("6. the single round under another law of scattering, error over zeta^2 at zeta = 0.05:")
for p2 in (-0.5, -0.25, 0.0, 0.25, 0.5):
    gam = (1 + p2) / 4
    z = 0.05
    aa = 2 * (1 - math.exp(-z / 2))
    print(f"   <P2>={p2:+.2f}: {(1 - aa * (1 - 2 * gam) - math.exp(-(1 - 2 * gam) * z)) / z ** 2:+.6f}")

# 7. time relaxed: sum_{j<=m} w_j a_j(gamma), rest to M (no stress): error against exp(-(1-2 gamma) zeta)
print("7. time relaxed, order m: error of the stress at gamma, slope between zeta = 0.02 and 0.01")
for m in (1, 2, 3, 4):
    for gam in (0.25, 0.35, 0.45):
        errs = []
        for z in (0.02, 0.01):
            q = 1 - math.exp(-z)
            s = sum(math.exp(-z) * q ** j * sum(float(cc) * gam ** k for k, cc in enumerate(a[j])) for j in range(m + 1))
            errs.append(abs(s - math.exp(-(1 - 2 * gam) * z)))
        print(f"   m={m} gamma={gam}: slope {math.log(errs[0] / errs[1]) / math.log(2):.3f}")

# 8. a step of two rounds cannot be of the order 3: the divided difference of the exact stress at K+2 nodes
print("8. sum_j w_j exp(-(1-2 gamma_j) zeta) over (2 zeta)^(K+1)/(K+1)!  (tends to 1):")
for K in (1, 2, 3):
    g = [0.25 + 0.24 * i / (K + 1) for i in range(K + 2)]
    w = []
    for j in range(K + 2):
        d = 1.0
        for i in range(K + 2):
            if i != j:
                d *= g[j] - g[i]
        w.append(1 / d)
    row = []
    for z in (0.4, 0.2, 0.1, 0.05):
        s = sum(wj * math.exp(-(1 - 2 * gj) * z) for wj, gj in zip(w, g))
        row.append(s / ((2 * z) ** (K + 1) / factorial(K + 1)))
    print(f"   K={K}: " + " ".join(f"{x:.5f}" for x in row))
