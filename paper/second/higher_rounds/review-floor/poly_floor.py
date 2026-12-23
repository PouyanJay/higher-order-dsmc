"""Algebra of the stress in schemes built in rounds. Exact fractions.

A group carries (poly, rounds): poly is its stress over A(f) as a polynomial in
gamma and zeta, {(i, j): coefficient of zeta^i gamma^j}; rounds is the number of
rounds needed to have it. Rule: leaf f -> 1, leaf M -> 0,
G(g,h) -> gamma (p_g + p_h), rounds = max + 1; a mix does not add a round.
Series in zeta are cut after zeta^D.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial, comb
import numpy as np

D = 9  # highest power of zeta kept


def padd(p, q, a=F(1), b=F(1)):
    r = {}
    for k, v in p.items():
        r[k] = r.get(k, F(0)) + a * v
    for k, v in q.items():
        r[k] = r.get(k, F(0)) + b * v
    return {k: v for k, v in r.items() if v != 0}


def pmul(p, q):
    r = {}
    for (i1, j1), v1 in p.items():
        for (i2, j2), v2 in q.items():
            if i1 + i2 <= D:
                k = (i1 + i2, j1 + j2)
                r[k] = r.get(k, F(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


ONE = {(0, 0): F(1)}
ZETA = {(1, 0): F(1)}
GAMMA = {(0, 1): F(1)}


class Group:
    def __init__(self, poly, rounds):
        self.poly, self.rounds = poly, rounds


def leaf_f():
    return Group(dict(ONE), 0)


def leaf_M():
    return Group({}, 0)


def G(g, h):
    return Group(pmul(GAMMA, padd(g.poly, h.poly)), max(g.rounds, h.rounds) + 1)


def mix(parts):
    """parts: list of (share polynomial in zeta as dict, Group)"""
    p = {}
    for s, g in parts:
        p = padd(p, pmul(s, g.poly))
    return Group(p, max(g.rounds for _, g in parts))


def const(x):
    return {(0, 0): F(x)}


def zpoly(coeffs):
    return {(i, 0): F(c) for i, c in enumerate(coeffs) if c != 0 and i <= D}


def exact_series():
    """exp(-(1-2 gamma) zeta) up to zeta^D"""
    p = {}
    for k in range(D + 1):
        for j in range(k + 1):
            # (2g-1)^k = sum_j C(k,j) (2g)^j (-1)^(k-j)
            p[(k, j)] = F(comb(k, j) * 2 ** j * (-1) ** (k - j), factorial(k))
    return p


EXACT = exact_series()


def first_error(p):
    d = padd(p, EXACT, F(1), F(-1))
    if not d:
        return None, None
    i0 = min(i for i, _ in d)
    return i0, {j: v for (i, j), v in d.items() if i == i0}


def gdeg(p):
    return max((j for _, j in p), default=0)


def gdeg_at_order(p, i):
    return max((j for (ii, j) in p if ii == i), default=-1)


# ---------- H-DSMC ----------
def hdsmc_groups(m):
    f = [leaf_f()]
    for j in range(m):
        parts = [(const(F(1, j + 1)), G(f[l], f[j - l])) for l in range(j + 1)]
        f.append(mix(parts))
    return f


def hdsmc_shares(m):
    c = [[F(0)] * (m + 2) for _ in range(m + 2)]
    c[0][0] = F(1)
    for k in range(m + 1):
        for j in range(m + 1):
            c[k + 1][j] = (j * c[k][j - 1] if j >= 1 else 0) - (j + 1) * c[k][j]
    return [zpoly([c[k][j] / factorial(k) if k >= j else 0 for k in range(m + 1)]) for j in range(m + 1)]


def hdsmc(m):
    f = hdsmc_groups(m)
    a = hdsmc_shares(m)
    return mix(list(zip(a, f)))


def nanbu(g):
    return mix([(padd(ONE, ZETA, F(1), F(-1)), g), (ZETA, G(g, g))])


def heun():
    f = leaf_f()
    return mix([(const(F(1, 2)), f), (const(F(1, 2)), nanbu(nanbu(f)))])


def rk3():
    f = leaf_f()
    u2 = mix([(const(F(3, 4)), f), (const(F(1, 4)), nanbu(nanbu(f)))])
    return mix([(const(F(1, 3)), f), (const(F(2, 3)), nanbu(u2))])


def series_exp_minus():
    return zpoly([F((-1) ** k, factorial(k)) for k in range(D + 1)])


def relaxed(m):
    """time relaxed: Wild's weights w_j = e^-z (1-e^-z)^j up to j=m, the rest to M"""
    e = series_exp_minus()
    q = padd(ONE, e, F(1), F(-1))
    f = hdsmc_groups(m)
    parts, w, tot = [], dict(e), {}
    for j in range(m + 1):
        parts.append((w, f[j]))
        tot = padd(tot, w)
        w = pmul(w, q)
    parts.append((padd(ONE, tot, F(1), F(-1)), leaf_M()))
    return mix(parts)


print("scheme            rounds  degree in gamma  first power of zeta in the error  its factor (polynomial in gamma, by power)")
rows = [("Nanbu", nanbu(leaf_f()))] + [(f"H-DSMC order {m}", hdsmc(m)) for m in range(1, 7)]
rows += [("Heun (RK 2)", heun()), ("eq:stages (RK 3)", rk3())]
rows += [(f"time relaxed {m}", relaxed(m)) for m in range(1, 4)]
for name, g in rows:
    i0, fac = first_error(g.poly)
    facs = ", ".join(f"g^{j}: {v}" for j, v in sorted(fac.items()))
    print(f"{name:17s} {g.rounds:4d}    {gdeg(g.poly):4d}             zeta^{i0}       {facs}")

# H-DSMC stress = r_m((1-2 gamma) zeta) exactly, and A(f_j) at gamma = 1/4
print("\nH-DSMC: is the stress exactly r_m(x), x=(1-2gamma)zeta ?")
for m in range(1, 7):
    target = {k: v for k, v in EXACT.items() if k[0] <= m}
    print(f" order {m}: {padd(hdsmc(m).poly, target, F(1), F(-1)) == {}}", end=";")
print()
fj = hdsmc_groups(6)
vals = [sum(v * F(1, 4) ** j for (i, j), v in g.poly.items()) for g in fj]
print(" A(f_j)/A(f) at gamma=1/4:", [str(v) for v in vals], " binom(2j,j)/4^j:", [str(F(comb(2 * j, j), 4 ** j)) for j in range(7)])
print(" rounds needed for the groups f_0..f_6:", [g.rounds for g in fj], " degree in gamma:", [gdeg(g.poly) for g in fj])

# ---------- all histories that fit in K rounds ----------
def all_trees(K):
    """polynomials in gamma (list of Fractions, index = power) of all trees of depth <= K over leaves f, M"""
    level = [[F(1)], [F(0)]]  # f, M
    seen = list(level)
    for _ in range(K):
        new = list(level)
        for a, b in combinations_with_replacement(range(len(seen)), 2):
            pa, pb = seen[a], seen[b]
            n = max(len(pa), len(pb))
            s = [(pa[i] if i < len(pa) else 0) + (pb[i] if i < len(pb) else 0) for i in range(n)]
            new.append([F(0)] + s)
        seen = level + new[len(level):]
    return seen


def target_poly(k):
    """(2g-1)^k / k!"""
    return [F(comb(k, j) * 2 ** j * (-1) ** (k - j), factorial(k)) for j in range(k + 1)]


def rank_exact(rows):
    rows = [r[:] for r in rows]
    rk, ncol = 0, len(rows[0])
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][c] != 0:
                fct = rows[i][c] / rows[rk][c]
                rows[i] = [x - fct * y for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk


print("\nAll histories that fit in K rounds (leaves f and M), shares of any sign:")
print(" K  histories  distinct polys  highest degree  rank of span | in span? (2g-1)^k/k! for k=0..K+1 (exact rank test) | least squares on 26 gases, gamma=0.25..0.5: rms residual for k=K, k=K+1 | same over rms of the target")
gam = np.linspace(0.25, 0.5, 26)
for K in [1, 2, 3, 4]:
    trees = all_trees(K)
    W = K + 3
    rows = [t + [F(0)] * (W - len(t)) for t in trees]
    distinct = len({tuple(r) for r in rows})
    rk = rank_exact(rows)
    insp = []
    for k in range(K + 2):
        t = target_poly(k)
        t = t + [F(0)] * (W - len(t))
        insp.append(rank_exact(rows + [t]) == rk)
    Mx = np.array([[float(sum(c * F(g).limit_denominator(10**6) ** j for j, c in enumerate(t))) for g in gam] for t in trees]).T
    res = []
    for k in (K, K + 1):
        y = np.array([(2 * g - 1) ** k / factorial(k) for g in gam])
        sol, *_ = np.linalg.lstsq(Mx, y, rcond=None)
        r = Mx @ sol - y
        res.append((np.sqrt(np.mean(r ** 2)), np.sqrt(np.mean(r ** 2)) / np.sqrt(np.mean(y ** 2))))
    print(f" {K}  {len(trees):6d}    {distinct:6d}          {max(len(t) for t in trees)-1}             {rk}          | {insp} | {res[0][0]:.1e}, {res[1][0]:.3e} | {res[0][1]:.1e}, {res[1][1]:.3e}")

# ---------- a bound that no shares can beat, at a given zeta ----------
print("\nNo shares can do better than this (divided difference over K+2 gases, gamma at Chebyshev points of [1/4,1/2]):")
print(" lower bound of the largest stress error among the K+2 gases, for ANY polynomial of degree <= K in gamma,")
print(" and the best that the histories of K rounds reach on the same K+2 gases (least squares, largest error)")
print(" K   zeta    bound           bound/zeta^(K+1)   limit 2^(K+1)/((K+1)! sum|omega|)   best largest error found   H-DSMC order K: largest error")
for K in [1, 2, 3]:
    j = np.arange(K + 2)
    g = 0.375 + 0.125 * np.cos(np.pi * j / (K + 1))
    om = np.array([1.0 / np.prod([g[a] - g[b] for b in range(K + 2) if b != a]) for a in range(K + 2)])
    # checks of the divided difference
    chk = [float(np.sum(om * g ** k)) for k in range(K + 2)]
    lim = 2 ** (K + 1) / factorial(K + 1) / np.sum(np.abs(om))
    trees = all_trees(K)
    Mx = np.array([[float(sum(float(c) * gg ** jj for jj, c in enumerate(t))) for gg in g] for t in trees]).T
    hd = hdsmc(K).poly
    for z in [0.4, 0.2, 0.1, 0.05]:
        y = np.exp(-(1 - 2 * g) * z)
        bound = abs(np.sum(om * y)) / np.sum(np.abs(om))
        # equi-oscillating residual is the best on K+2 points: e_j = s * sign(omega_j)
        best = bound
        # confirm by least squares that the trees reach no less: residual of projection in max norm
        sol, *_ = np.linalg.lstsq(Mx, y, rcond=None)
        ls_max = np.max(np.abs(Mx @ sol - y))
        hval = np.array([sum(float(v) * z ** i * gg ** jj for (i, jj), v in hd.items()) for gg in g])
        print(f" {K}   {z:5.2f}   {bound:.6e}    {bound / z ** (K + 1):.6f}          {lim:.6f}                      {ls_max:.6e}            {np.max(np.abs(hval - y)):.6e}")
    print(f"     (divided difference of gamma^k, k=0..K+1: {[round(c, 10) for c in chk]})")

# ---------- a scheme tuned to one gas ----------
print("\nA scheme tuned to one gas: one round, (1-a) f + a G(f,f), a = 2(1-exp(-zeta/2)) (depends on zeta alone)")
for z in [0.5, 0.1]:
    a = 2 * (1 - np.exp(-z / 2))
    for th in [0.0, 0.5]:
        gm = (1 + th) / 4
        print(f"  zeta {z}: theta {th}: stress left {1 - a + 2 * gm * a:.6f}, exact {np.exp(-(1 - 2 * gm) * z):.6f}, error {1 - a + 2 * gm * a - np.exp(-(1 - 2 * gm) * z):+.2e}")
