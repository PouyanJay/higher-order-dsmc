"""Particle checks of the rule A(G(g,h)) = gamma [A(g) + A(h)] and of the single round of the text.

Maxwell molecules: every pair collides (or is a dummy with the probability theta).
The stress is measured as the part without trace of the second moment about zero, component xx.
"""
import numpy as np

rng = np.random.default_rng(20261219)
N = 4_000_000           # particles in each of g and h


def gas(tx, ty, tz, n=N, shift=(0.0, 0.0, 0.0)):
    v = rng.standard_normal((n, 3)) * np.sqrt([tx, ty, tz])
    v -= v.mean(axis=0)
    return v + np.asarray(shift)


def stress(v, w=None):
    """xx component of the traceless second moment about zero; w are signed weights that add up to one."""
    if w is None:
        return np.mean(v[:, 0] ** 2 - (v ** 2).sum(axis=1) / 3)
    return np.sum(w * (v[:, 0] ** 2 - (v ** 2).sum(axis=1) / 3))


def directions(ghat, cosx):
    """Unit vectors at the angle chi from ghat, any azimuth."""
    n = len(ghat)
    phi = rng.uniform(0, 2 * np.pi, n)
    # a vector not parallel to ghat
    t = np.where(np.abs(ghat[:, [0]]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = np.cross(ghat, t)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(ghat, e1)
    sinx = np.sqrt(np.clip(1 - cosx ** 2, 0, None))
    return cosx[:, None] * ghat + sinx[:, None] * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)


def collide(v1, v2, law="even", theta=0.0):
    """One meeting of each v1[i] with v2[i]. Returns the two partners after it."""
    n = len(v1)
    cm = 0.5 * (v1 + v2)
    rel = v1 - v2
    size = np.linalg.norm(rel, axis=1)
    ghat = rel / size[:, None]
    if law == "even":
        cosx = rng.uniform(-1, 1, n)
    elif law == "forward":          # cos chi even on [0, 1]:  <P1> = 1/2, <P2> = 0
        cosx = rng.uniform(0, 1, n)
    elif isinstance(law, float):    # one angle chi for every collision
        cosx = np.full(n, np.cos(law))
    else:
        raise ValueError(law)
    s = directions(ghat, cosx)
    o1 = cm + 0.5 * size[:, None] * s
    o2 = cm - 0.5 * size[:, None] * s
    if theta > 0:
        dummy = rng.uniform(size=n) < theta
        o1[dummy] = v1[dummy]
        o2[dummy] = v2[dummy]
    return o1, o2


def p2(law):
    if law == "even" or law == "forward":
        return 0.0
    return 0.5 * (3 * np.cos(law) ** 2 - 1)


print("A. A(G(g,h)) / [A(g)+A(h)] for two different gases of one mean velocity")
g = gas(3.0, 0.5, 0.5)
h = gas(0.4, 1.2, 2.0)
Ag, Ah = stress(g), stress(h)
print(f"   A(g) = {Ag:+.4f}, A(h) = {Ah:+.4f}")
for law, theta in (("even", 0.0), ("even", 0.3), ("even", 0.7), ("forward", 0.0),
                   (np.pi / 2, 0.0), (np.pi / 3, 0.0), (np.pi / 6, 0.0), (2.5, 0.0)):
    o1, o2 = collide(g, h, law, theta)
    both = 0.5 * (stress(o1) + stress(o2))
    want = (1 - theta) * (1 + p2(law)) / 4 + theta / 2
    name = law if isinstance(law, str) else f"chi={law:.4f}"
    print(f"   law {name:11s} theta={theta}: both partners {both / (Ag + Ah):.5f}  (gamma = {want:.5f});"
          f"  partner of g alone {stress(o1) / (Ag + Ah):.5f}, of h alone {stress(o2) / (Ag + Ah):.5f}")

print("B. two gases of different mean velocities (the rule is not to hold)")
g2 = gas(3.0, 0.5, 0.5, shift=(1.0, 0, 0))
h2 = gas(0.4, 1.2, 2.0, shift=(-1.0, 0, 0))
o1, o2 = collide(g2, h2, "even")
both = 0.5 * (stress(o1) + stress(o2))
print(f"   A(G)/[A(g)+A(h)] about zero: {both / (stress(g2) + stress(h2)):.5f}  (1/4 would be the rule)")

print("C. signed g and h: g = 2 g1 - g2, h = 3 h1 - 2 h2, all of one mean velocity")
g1, g2_ = gas(3.0, 0.5, 0.5), gas(1.0, 2.0, 0.2)
h1, h2_ = gas(0.4, 1.2, 2.0), gas(2.5, 0.3, 1.0)
Asg = 2 * stress(g1) - stress(g2_)
Ash = 3 * stress(h1) - 2 * stress(h2_)
for theta in (0.0, 0.4):
    tot = 0.0
    for cg, gg in ((2, g1), (-1, g2_)):
        for ch, hh in ((3, h1), (-2, h2_)):
            perm = rng.permutation(N)
            o1, o2 = collide(gg, hh[perm], "even", theta)
            tot += cg * ch * 0.5 * (stress(o1) + stress(o2))
    print(f"   theta={theta}: A(G(g,h)) = {tot:+.4f}, gamma [A(g)+A(h)] = {(1 + theta) / 4 * (Asg + Ash):+.4f}")

print("D. the single round (1-a) f + a G(f,f), a = 2 (1 - exp(-zeta/2)), 20 gases of 2 million each")
n = 2_000_000
for theta in (0.0, 0.5):
    for zeta in (0.3, 0.8, 1.2):
        a = 2 * (1 - np.exp(-zeta / 2))
        ratios = []
        for rep in range(20):
            f = gas(3.0, 0.5, 0.5, n)
            A0 = stress(f)
            k = int(round(a * n / 2))            # pairs
            idx = rng.permutation(n)
            i, j = idx[:k], idx[k:2 * k]
            o1, o2 = collide(f[i], f[j], "even", theta)
            f[i], f[j] = o1, o2
            ratios.append(stress(f) / A0)
        r = np.array(ratios)
        sol = np.exp(-(1 - theta) * zeta / 2)
        rule = 1 - a * (1 - theta) / 2
        print(f"   theta={theta} zeta={zeta}: a={a:.4f}; left {r.mean():.6f} +- {r.std(ddof=1) / np.sqrt(len(r)):.6f};"
              f" solution {sol:.6f}; by the rule {rule:.6f}; left - solution = {r.mean() - sol:+.6f}")
