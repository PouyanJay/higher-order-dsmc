"""Part D of particles.py again, with its own collide() and directions(), another seed and 100 gases,
to see whether the 3.3 standard errors of the first run come back."""
import numpy as np
import importlib.util, sys, io, contextlib

# take the functions of particles.py without running its checks
src = open("particles.py").read().split('print("A.')[0]
ns = {}
exec(src, ns)
ns["rng"] = np.random.default_rng(424242)
exec("def setrng(r):\n    global rng\n    rng = r", ns)
ns["setrng"](np.random.default_rng(424242))
rng = ns["rng"]
gas, stress, collide = ns["gas"], ns["stress"], ns["collide"]
n, reps = 2_000_000, 100
for theta in (0.5,):
    for zeta in (0.3, 0.8, 1.2):
        a = 2 * (1 - np.exp(-zeta / 2))
        r = []
        for rep in range(reps):
            f = gas(3.0, 0.5, 0.5, n)
            A0 = stress(f)
            k = int(round(a * n / 2))
            idx = rng.permutation(n)
            i, j = idx[:k], idx[k:2 * k]
            o1, o2 = collide(f[i], f[j], "even", theta)
            f[i], f[j] = o1, o2
            r.append(stress(f) / A0)
        r = np.array(r)
        rule = 1 - a * (1 - theta) / 2
        se = r.std(ddof=1) / np.sqrt(reps)
        print(f"theta={theta} zeta={zeta}: left {r.mean():.6f} +- {se:.6f}; by the rule {rule:.6f} ({(r.mean() - rule) / se:+.2f} s.e.)")
