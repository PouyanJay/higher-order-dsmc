"""g and h share one mean velocity w that is not the velocity u = 0 about which the stress A is taken.
By hand: A(G(g,h)) - [A(g)+A(h)]/4 = half of the traceless part of (w-u)(w-u); xx part for w = (1,0,0): 1/3."""
import numpy as np
rng = np.random.default_rng(5)
n = 4_000_000
def gas(t, w):
    v = rng.standard_normal((n, 3)) * np.sqrt(t)
    return v - v.mean(axis=0) + np.asarray(w)
def stress(v):
    return np.mean(v[:, 0] ** 2 - (v ** 2).sum(axis=1) / 3)
for w in ((0.0, 0, 0), (1.0, 0, 0)):
    g, h = gas([3.0, 0.5, 0.5], w), gas([0.4, 1.2, 2.0], w)
    cm, size = 0.5 * (g + h), np.linalg.norm(g - h, axis=1, keepdims=True)
    s = rng.standard_normal((n, 3)); s /= np.linalg.norm(s, axis=1, keepdims=True)
    out = 0.5 * (stress(cm + 0.5 * size * s) + stress(cm - 0.5 * size * s))
    print(f"common mean velocity {w}: A(G) = {out:+.4f}, [A(g)+A(h)]/4 = {(stress(g) + stress(h)) / 4:+.4f}, difference {out - (stress(g) + stress(h)) / 4:+.4f}")
