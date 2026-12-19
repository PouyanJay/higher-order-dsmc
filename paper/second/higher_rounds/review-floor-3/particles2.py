"""A second, longer run of the two particle checks whose first run was not clear:
D with dummy collisions (was 3.3 standard errors off the rule in one of three cases), and C with signed gases.
"""
import sys
import numpy as np

sys.path.insert(0, ".")
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7
rng = np.random.default_rng(seed)


def gas(tx, ty, tz, n):
    v = rng.standard_normal((n, 3)) * np.sqrt([tx, ty, tz])
    v -= v.mean(axis=0)
    return v


def stress(v):
    return np.mean(v[:, 0] ** 2 - (v ** 2).sum(axis=1) / 3)


def collide(v1, v2, theta=0.0):
    n = len(v1)
    cm = 0.5 * (v1 + v2)
    size = np.linalg.norm(v1 - v2, axis=1)
    s = rng.standard_normal((n, 3))
    s /= np.linalg.norm(s, axis=1, keepdims=True)      # even scattering
    o1 = cm + 0.5 * size[:, None] * s
    o2 = cm - 0.5 * size[:, None] * s
    if theta > 0:
        dummy = rng.uniform(size=n) < theta
        o1[dummy] = v1[dummy]
        o2[dummy] = v2[dummy]
    return o1, o2


n = 1_000_000
reps = 200
print(f"seed {seed}; D: the single round, {reps} gases of {n}")
for theta in (0.0, 0.5):
    for zeta in (0.3, 1.2):
        a = 2 * (1 - np.exp(-zeta / 2))
        num, den = [], []
        for rep in range(reps):
            f = gas(3.0, 0.5, 0.5, n)
            A0 = stress(f)
            k = int(round(a * n / 2))
            idx = rng.permutation(n)
            i, j = idx[:k], idx[k:2 * k]
            o1, o2 = collide(f[i], f[j], theta)
            f[i], f[j] = o1, o2
            num.append(stress(f))
            den.append(A0)
        r = np.array(num) / np.array(den)
        sol = np.exp(-(1 - theta) * zeta / 2)
        rule = 1 - (2 * k / n) * (1 - theta) / 2
        se = r.std(ddof=1) / np.sqrt(reps)
        print(f"   theta={theta} zeta={zeta}: left {r.mean():.6f} +- {se:.6f}; by the rule {rule:.6f}"
              f" ({(r.mean() - rule) / se:+.2f} s.e.); solution {sol:.6f} ({(r.mean() - sol) / se:+.1f} s.e.)")

print(f"C: signed g = 2 g1 - g2, h = 3 h1 - 2 h2, 40 repeats of {n}")
for theta in (0.0, 0.4):
    d = []
    for rep in range(40):
        g1, g2 = gas(3.0, 0.5, 0.5, n), gas(1.0, 2.0, 0.2, n)
        h1, h2 = gas(0.4, 1.2, 2.0, n), gas(2.5, 0.3, 1.0, n)
        Ag = 2 * stress(g1) - stress(g2)
        Ah = 3 * stress(h1) - 2 * stress(h2)
        tot = 0.0
        for cg, gg in ((2, g1), (-1, g2)):
            for ch, hh in ((3, h1), (-2, h2)):
                o1, o2 = collide(gg, hh[rng.permutation(n)], theta)
                tot += cg * ch * 0.5 * (stress(o1) + stress(o2))
        d.append(tot / (Ag + Ah))
    d = np.array(d)
    print(f"   theta={theta}: A(G(g,h)) / [A(g)+A(h)] = {d.mean():.5f} +- {d.std(ddof=1) / np.sqrt(len(d)):.5f}; gamma = {(1 + theta) / 4:.5f}")
