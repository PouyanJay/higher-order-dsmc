"""A second reading of prop:fewest: small exact arithmetic, no simulation.

Polynomials in (zeta, gamma) are dicts {(i, j): Fraction} for zeta^i gamma^j.
"""
from fractions import Fraction as F
from math import comb, factorial
import random

import numpy as np

random.seed(7)


# ---------- polynomials in zeta and gamma ----------
def add(p, q, a=1, b=1):
    out = {}
    for k, v in p.items():
        out[k] = out.get(k, 0) + a * v
    for k, v in q.items():
        out[k] = out.get(k, 0) + b * v
    return {k: v for k, v in out.items() if v != 0}


def mul(p, q):
    out = {}
    for (i, j), v in p.items():
        for (k, l), w in q.items():
            out[(i + k, j + l)] = out.get((i + k, j + l), 0) + v * w
    return {k: v for k, v in out.items() if v != 0}


ONE = {(0, 0): F(1)}
Z = {(1, 0): F(1)}
G1 = {(0, 1): F(1)}


def scale(p, c):
    return {k: v * c for k, v in p.items() if v * c != 0}


def gdeg(p):
    return max((j for (_, j) in p), default=0)


def r_m(m):
    """sum_k (-x)^k / k!, x = (1 - 2 gamma) zeta, as a polynomial in zeta, gamma."""
    x = add(scale(Z, F(1)), mul(Z, G1), 1, -2)
    out, power = dict(ONE), dict(ONE)
    for k in range(1, m + 1):
        power = mul(power, x)
        out = add(out, scale(power, F((-1) ** k, factorial(k))))
    return out


def stirling2(n, k):
    return sum(F((-1) ** (k - i) * comb(k, i) * i ** n, factorial(k)) for i in range(k + 1))


def share(m, j):
    out = {}
    for k in range(j, m + 1):
        c = (-1) ** (k - j) * factorial(j) * stirling2(k + 1, j + 1)
        if c:
            out[(k, 0)] = F(c, factorial(k))
    return out


print("1. H-DSMC: the stress of the groups and of the step, for every gamma")
for m in range(1, 7):
    alpha = [dict(ONE)]  # stress of the group j over A(f)
    for j in range(m):
        s = {}
        for l in range(j + 1):
            s = add(s, add(alpha[l], alpha[j - l]))
        alpha.append(scale(mul(G1, s), F(1, j + 1)))  # eq:groups with eq:passed-on
    for j, a in enumerate(alpha):  # closed form (2 gamma)_j / j!
        closed = dict(ONE)
        for i in range(j):
            closed = mul(closed, add(scale(G1, F(2)), scale(ONE, F(i))))
        assert a == scale(closed, F(1, factorial(j))) or (j == 0 and a == ONE), (m, j)
    step = {}
    for j in range(m + 1):
        step = add(step, mul(share(m, j), alpha[j]))
    ok = step == r_m(m)
    total = {}
    for j in range(m + 1):
        total = add(total, share(m, j))
    print(f"   order {m}: rounds {m}, degree in gamma {gdeg(step)}, stress = r_m((1-2 gamma) zeta): {ok}, shares add up to one: {total == ONE}")
    assert ok and gdeg(step) == m

print("2. Runge-Kutta rounds: Heun and eq:stages")
E = add(add(ONE, Z, 1, -1), scale(mul(Z, G1), F(2)))  # a step of Nanbu's scheme on the stress
heun = add(scale(ONE, F(1, 2)), scale(mul(E, E), F(1, 2)))
three = add(scale(ONE, F(1, 3)), scale(mul(E, add(scale(ONE, F(3, 4)), scale(mul(E, E), F(1, 4)))), F(2, 3)))
print(f"   order 2: degree in gamma {gdeg(heun)}, equals r_2: {heun == r_m(2)}")
print(f"   order 3: degree in gamma {gdeg(three)}, equals r_3: {three == r_m(3)}")
assert heun == r_m(2) and three == r_m(3)
# pairs over N: Heun, half of the cell twice; order 3: a sixth twice, then two thirds
print("   pairs over N zeta: order 2:", F(1, 4) + F(1, 4), " order 3:", F(1, 12) * 2 + F(1, 3))

print("3. Time relaxed method of the order m, weights (1-tau) tau^k for k <= m and tau^(m+1) to equilibrium")
for m in range(1, 6):
    for gamma in (0.25, 0.3, 0.45, 0.125):
        errs = []
        for zeta in (0.02, 0.01):
            tau = 1 - np.exp(-zeta)
            alpha, s = [1.0], 1.0
            for j in range(m):
                alpha.append(2 * gamma / (j + 1) * s)
                s += alpha[-1]
            stress = sum((1 - tau) * tau ** j * alpha[j] for j in range(m + 1))
            errs.append(stress - np.exp(-(1 - 2 * gamma) * zeta))
        slope = np.log(errs[0] / errs[1]) / np.log(2)
        if gamma == 0.3:
            print(f"   order {m}, gamma {gamma}: error at zeta 0.01 {errs[1]:.3e}, slope {slope:.3f} (to be {m + 1})")
        assert abs(slope - (m + 1)) < 0.05, (m, gamma, slope)

print("4. Divided differences")
for K in range(0, 8):
    gs = random.sample([F(1, 4) + F(i, 400) for i in range(100)], K + 2)
    om = []
    for j in range(K + 2):
        d = F(1)
        for i in range(K + 2):
            if i != j:
                d *= gs[j] - gs[i]
        om.append(1 / d)
    low = all(sum(w * g ** k for w, g in zip(om, gs)) == 0 for k in range(K + 1))
    top = sum(w * g ** (K + 1) for w, g in zip(om, gs))
    low2 = all(sum(w * (2 * g - 1) ** k for w, g in zip(om, gs)) == 0 for k in range(K + 1))
    top2 = sum(w * (2 * g - 1) ** (K + 1) for w, g in zip(om, gs))
    assert low and top == 1 and low2 and top2 == 2 ** (K + 1)
    # the whole sum, numerically, over zeta^(K+1): to tend to 2^(K+1)/(K+1)!
    z = 1e-2
    whole = sum(float(w) * np.exp(-(1 - 2 * float(g)) * z) for w, g in zip(om, gs)) / z ** (K + 1)
    if K < 4:
        print(f"   K={K}: powers up to K vanish, power K+1 gives {top}; with (2 gamma - 1): {top2} = 2^{K + 1}; sum/zeta^(K+1) at 0.01 = {whole:.5f}, 2^(K+1)/(K+1)! = {2 ** (K + 1) / factorial(K + 1):.5f}")

print("5. The example: one round, a = 2 (1 - exp(-zeta/2)); stress left = 1 - a (1 - 2 gamma)")
for theta in (0.0, 0.2, 0.5):
    gamma = (1 + theta) / 4
    errs = []
    for zeta in (0.2, 0.1, 0.05):
        a = 2 * (1 - np.exp(-zeta / 2))
        errs.append(1 - a * (1 - 2 * gamma) - np.exp(-(1 - 2 * gamma) * zeta))
    lead = (1 - 2 * gamma) * (4 * gamma - 1) / 4
    print(f"   theta {theta}: errors {errs[0]:.3e} {errs[1]:.3e} {errs[2]:.3e}; error/zeta^2 at 0.05 = {errs[2] / 0.05 ** 2:.5f}, (1-2g)(4g-1)/4 = {lead:.5f}")
print("   a <= 1 up to zeta = 2 ln 2 =", 2 * np.log(2))


# ---------- moments of signed groups, exactly ----------
def dev(M):
    t = (M[0][0] + M[1][1] + M[2][2]) / 3
    return [[M[i][j] - (t if i == j else 0) for j in range(3)] for i in range(3)]


def outer(a, b):
    return [[a[i] * b[j] for j in range(3)] for i in range(3)]


class Gas:
    """mass, first moment and second moment about the origin (enough to follow the stress)."""

    def __init__(self, mass, m1, M2):
        self.mass, self.m1, self.M2 = mass, m1, M2

    @staticmethod
    def points(weights, vs):
        mass = sum(weights)
        m1 = [sum(w * v[i] for w, v in zip(weights, vs)) for i in range(3)]
        M2 = [[sum(w * v[i] * v[j] for w, v in zip(weights, vs)) for j in range(3)] for i in range(3)]
        return Gas(mass, m1, M2)

    def stress(self, u):
        # traceless part of the second moment about u
        M = [[self.M2[i][j] - u[i] * self.m1[j] - self.m1[i] * u[j] + u[i] * u[j] * self.mass for j in range(3)] for i in range(3)]
        return dev(M)


def mix(shares, gases):
    mass = sum(s * g.mass for s, g in zip(shares, gases))
    m1 = [sum(s * g.m1[i] for s, g in zip(shares, gases)) for i in range(3)]
    M2 = [[sum(s * g.M2[i][j] for s, g in zip(shares, gases)) for j in range(3)] for i in range(3)]
    return Gas(mass, m1, M2)


def gain(g, h, theta):
    """G(g,h) for Maxwell molecules that scatter evenly, a share theta of dummy collisions.
    A true collision of the points a, b leaves, for either partner, the second moment
    (a+b)(a+b)^T/4 + |a-b|^2 I/12; summed with the weights g_i h_j this is bilinear."""
    tr_g = sum(g.M2[i][i] for i in range(3))
    tr_h = sum(h.M2[i][i] for i in range(3))
    dot = sum(g.m1[i] * h.m1[i] for i in range(3))
    iso = (tr_g * h.mass + tr_h * g.mass - 2 * dot) / 12
    M2 = [[(g.M2[i][j] * h.mass + h.M2[i][j] * g.mass + g.m1[i] * h.m1[j] + h.m1[i] * g.m1[j]) / 4 + (iso if i == j else 0) for j in range(3)] for i in range(3)]
    true = Gas(g.mass * h.mass, [(g.m1[i] * h.mass + h.m1[i] * g.mass) / 2 for i in range(3)], M2)
    dummy = mix([h.mass / 2, g.mass / 2], [g, h])
    return mix([1 - theta, theta], [true, dummy])


def rnd():
    return F(random.randint(-9, 9), random.randint(1, 5))


def signed_gas(u, mass=F(1)):
    """a signed gas of five points with the given mass and the mean velocity u"""
    while True:
        vs = [[rnd() for _ in range(3)] for _ in range(5)]
        w = [rnd() for _ in range(5)]
        # fix the mass with the last weight, then move all points so that the first moment is mass*u
        w[-1] = mass - sum(w[:-1])
        if any(x < 0 for x in w) and all(x != 0 for x in w):
            break
    m1 = [sum(wi * v[i] for wi, v in zip(w, vs)) for i in range(3)]
    shift = [(mass * u[i] - m1[i]) / mass for i in range(3)]
    vs = [[v[i] + shift[i] for i in range(3)] for v in vs]
    return Gas.points(w, vs)


print("6. eq:passed-on for signed g and h that add up to one and have one mean velocity")
u = [F(1, 3), F(-2), F(5, 7)]
bad = 0
for trial in range(200):
    theta = F(random.randint(0, 9), 10)
    gamma = (1 + theta) / 4
    g, h = signed_gas(u), signed_gas(u)
    out = gain(g, h, theta)
    assert out.mass == 1 and out.m1 == u
    A, Ag, Ah = out.stress(u), g.stress(u), h.stress(u)
    if any(A[i][j] != gamma * (Ag[i][j] + Ah[i][j]) for i in range(3) for j in range(3)):
        bad += 1
print(f"   200 signed pairs, shares of dummy collisions 0 to 0.9: {bad} failures")
# what breaks it
g, h = signed_gas(u, F(3, 2)), signed_gas(u)
A, Ag, Ah = gain(g, h, F(0)).stress(u), g.stress(u), h.stress(u)
print("   a group that adds up to 3/2: holds?", all(A[i][j] == (Ag[i][j] + Ah[i][j]) / 4 for i in range(3) for j in range(3)))
u2 = [F(1), F(0), F(0)]
g, h = signed_gas(u), signed_gas(u2)
um = [(u[i] + u2[i]) / 2 for i in range(3)]
A, Ag, Ah = gain(g, h, F(0)).stress(um), g.stress(u), h.stress(u2)
print("   two mean velocities: holds?", all(A[i][j] == (Ag[i][j] + Ah[i][j]) / 4 for i in range(3) for j in range(3)))

print("7. Random steps of the form: signed shares that add up to one, mixes fed to later rounds, equilibrium drawn")
f = signed_gas(u)
while any(x < 0 for x in [1]):
    pass
f = Gas.points([F(1, 4), F(1, 4), F(1, 2)], [[F(3), F(0), F(1)], [F(-1), F(2), F(0)], [F(0), F(-1), F(4)]])
u = f.m1
Af = f.stress(u)
ref = next((i, j) for i in range(3) for j in range(3) if Af[i][j] != 0)
energy = sum(f.M2[i][i] for i in range(3)) - sum(x * x for x in u)
eq = Gas(F(1), list(u), [[u[i] * u[j] + (energy / 3 if i == j else 0) for j in range(3)] for i in range(3)])


def random_step(K, theta, plan=None, with_eq=True):
    """returns the plan (so that the same shares serve every theta) and the stress left over A(f)"""
    make = plan is None
    plan = plan or []
    it = iter(plan)
    pool = [f] + ([eq] if with_eq else [])
    for k in range(K):
        new = []
        for _ in range(3):
            if make:
                i, j = random.randrange(len(pool)), random.randrange(len(pool))
                plan.append((i, j))
            else:
                i, j = next(it)
            new.append(gain(pool[i], pool[j], theta))
        pool += new
        for _ in range(2):  # mixes, signed shares that add up to one
            if make:
                idx = random.sample(range(len(pool)), min(3, len(pool)))
                s = [rnd() for _ in idx]
                s[-1] = 1 - sum(s[:-1])
                plan.append((idx, s))
            else:
                idx, s = next(it)
            pool.append(mix(s, [pool[i] for i in idx]))
    last = pool[-1]
    assert last.mass == 1 and last.m1 == u
    A = last.stress(u)
    ratio = A[ref[0]][ref[1]] / Af[ref[0]][ref[1]]
    assert all(A[i][j] == ratio * Af[i][j] for i in range(3) for j in range(3))
    return plan, ratio


for K in (1, 2, 3, 4):
    worst = 0
    for trial in range(40):
        thetas = random.sample([F(i, 40) for i in range(40)], K + 3)
        gammas = [(1 + t) / 4 for t in thetas]
        plan, r0 = random_step(K, thetas[0])
        vals = [r0] + [random_step(K, t, plan)[1] for t in thetas[1:]]
        # divided difference of the order K+1 over the first K+2 values: zero iff degree <= K
        dd = 0
        for j in range(K + 2):
            d = F(1)
            for i in range(K + 2):
                if i != j:
                    d *= gammas[j] - gammas[i]
            dd += vals[j] / d
        assert dd == 0, (K, trial)
    # without equilibrium the polynomial is one at gamma = 1/2 (theta = 1)
    plan, _ = random_step(K, F(0), None, with_eq=False)
    at_half = random_step(K, F(1), plan, with_eq=False)[1]
    print(f"   K={K}: 40 random steps, the divided difference of the order K+1 of the stress left is exactly zero; with no equilibrium, p(1/2) = {at_half}")

print("8. A law of scattering: the two partners together, and one alone")
rng = np.random.default_rng(3)


def devn(M):
    return M - np.trace(M) / 3 * np.eye(3)


for chi in (0.3, np.pi / 2, 2.0):
    a, b = rng.normal(size=3), rng.normal(size=3)
    w = a - b
    wn = np.linalg.norm(w)
    e0 = w / wn
    e1 = np.cross(e0, [1.0, 0.3, -0.2])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(e0, e1)
    both, one = np.zeros((3, 3)), np.zeros((3, 3))
    n = 64
    for phi in 2 * np.pi * np.arange(n) / n:
        s = np.cos(chi) * e0 + np.sin(chi) * (np.cos(phi) * e1 + np.sin(phi) * e2)
        v1 = (a + b) / 2 + wn / 2 * s
        v2 = (a + b) / 2 - wn / 2 * s
        both += (np.outer(v1, v1) + np.outer(v2, v2)) / 2 / n
        one += np.outer(v1, v1) / n
    P2 = (3 * np.cos(chi) ** 2 - 1) / 2
    gam = (1 + P2) / 4
    aa, bb, ab = devn(np.outer(a, a)), devn(np.outer(b, b)), devn(np.outer(a, b) + np.outer(b, a))
    pred_both = gam * (aa + bb) + (1 - P2) / 4 * ab  # the cross term has no mean for one mean velocity
    pred_one = pred_both + np.cos(chi) / 2 * (aa - bb)
    print(f"   chi {chi:.3f}: gamma {gam:.4f}; both partners off by {abs(devn(both) - pred_both).max():.1e}; one partner off by {abs(devn(one) - pred_one).max():.1e}; its extra term cos(chi)/2 = {np.cos(chi) / 2:+.3f}")
print("   gamma at chi = 90 degrees:", (1 - 0.5) / 4, " at chi = 0:", (1 + 1) / 4)
# the stress of the solution: dA/ds = (2 gamma - 1) A
print("   rate of the stress, 1 - 2 gamma: evenly", 1 - 2 * 0.25, "; chi = 90 degrees", 1 - 2 * 0.125)
