"""One round of separate pairs in which a pair may meet more than once.

The share a = 2 (1 - exp(-zeta/2)) of the particles is paired, and each pair meets n times, with n drawn from
a Poisson law of the mean zeta/2 with zero left out. Each meeting is a dummy with the probability theta, else a
collision by the law of scattering. This is not of the form of the proposition (a round there makes G(g,h), one
meeting). By hand the stress it leaves is exp(-(1-x) zeta/2), x = theta + (1-theta) <P2>, that of the solution,
for every theta and every law. Here it is run with particles.
"""
import numpy as np

rng = np.random.default_rng(31)


def gas(n):
    v = rng.standard_normal((n, 3)) * np.sqrt([3.0, 0.5, 0.5])
    return v - v.mean(axis=0)


def stress(v):
    return np.mean(v[:, 0] ** 2 - (v ** 2).sum(axis=1) / 3)


def turn(ghat, chi):
    n = len(ghat)
    if chi is None:
        s = rng.standard_normal((n, 3))
        return s / np.linalg.norm(s, axis=1, keepdims=True)
    t = np.where(np.abs(ghat[:, [0]]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = np.cross(ghat, t)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(ghat, e1)
    phi = rng.uniform(0, 2 * np.pi, n)[:, None]
    return np.cos(chi) * ghat + np.sin(chi) * (np.cos(phi) * e1 + np.sin(phi) * e2)


def meetings(k, lam):
    out = np.empty(0, dtype=int)
    while len(out) < k:
        d = rng.poisson(lam, 2 * k + 100)
        out = np.concatenate([out, d[d > 0]])
    return out[:k]


n, reps = 1_000_000, 60
print(f"{reps} gases of {n} particles; one round, a pair meets a Poisson number of times (zero left out)")
for chi, theta, zeta in ((None, 0.0, 0.6), (None, 0.5, 0.6), (None, 0.5, 1.2), (np.pi / 3, 0.0, 0.6),
                         (np.pi / 2, 0.3, 1.2), (0.5, 0.0, 1.2)):
    p2 = 0.0 if chi is None else 0.5 * (3 * np.cos(chi) ** 2 - 1)
    a = 2 * (1 - np.exp(-zeta / 2))
    r = []
    for rep in range(reps):
        f = gas(n)
        A0 = stress(f)
        k = int(round(a * n / 2))
        idx = rng.permutation(n)
        i, j = idx[:k], idx[k:2 * k]
        v1, v2 = f[i].copy(), f[j].copy()
        left = meetings(k, zeta / 2)
        while True:
            act = np.nonzero(left > 0)[0]
            if len(act) == 0:
                break
            real = act[rng.uniform(size=len(act)) >= theta]
            cm = 0.5 * (v1[real] + v2[real])
            rel = v1[real] - v2[real]
            size = np.linalg.norm(rel, axis=1, keepdims=True)
            s = turn(rel / size, chi)
            v1[real] = cm + 0.5 * size * s
            v2[real] = cm - 0.5 * size * s
            left[act] -= 1
        f[i], f[j] = v1, v2
        r.append(stress(f) / A0)
    r = np.array(r)
    x = theta + (1 - theta) * p2
    sol = np.exp(-(1 - x) * zeta / 2)
    once = 1 - a * (1 - x) / 2                        # the round of the text, one meeting
    se = r.std(ddof=1) / np.sqrt(reps)
    name = "even" if chi is None else f"chi={chi:.3f}"
    print(f"   {name:9s} theta={theta} zeta={zeta}: left {r.mean():.6f} +- {se:.6f}; solution {sol:.6f}"
          f" ({(r.mean() - sol) / se:+.1f} s.e.); the round with one meeting would leave {once:.6f}")
