"""Direct simulation of colliding pairs, to test A(G(g,h)) = gamma [A(g)+A(h)].

Two different anisotropic, non-Gaussian velocity distributions g and h with one
mean velocity u. Isotropic scattering. A share theta of the pairs is left as it
is (dummy collisions). The stress is the traceless part of the second moment,
about u, of BOTH outgoing particles together (the symmetric G of eq:gain).

Controls: (a) rules with a wrong gamma are scored against the same data,
(b) the same pairs with two DIFFERENT mean velocities, where the rule must fail,
(c) the outgoing particle that came from g alone (one-sided gain).
"""
import numpy as np

rng = np.random.default_rng(20261219)


def traceless(P):
    return P - np.trace(P) / 3.0 * np.eye(3)


def stress(v, u):
    w = v - u
    return traceless(w.T @ w / len(w))


def draw_g(n):
    # skewed, anisotropic: centred exponentials times a rotation
    x = rng.exponential(1.0, size=(n, 3)) - 1.0
    x *= np.array([1.6, 0.9, 0.5])
    th = 0.7
    Rm = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
    return x @ Rm.T


def draw_h(n):
    # bimodal along a tilted axis plus uniform noise, zero mean
    s = rng.choice([-1.0, 1.0], size=n)
    axis = np.array([0.2, 0.5, 1.0])
    axis /= np.linalg.norm(axis)
    x = s[:, None] * 1.3 * axis + rng.uniform(-1, 1, size=(n, 3)) * np.array([0.4, 1.1, 0.7])
    return x


def unit_sphere(n):
    z = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(ph), r * np.sin(ph), z], axis=1)


def collide(v, w, theta):
    n = len(v)
    V = 0.5 * (v + w)
    ur = np.linalg.norm(v - w, axis=1)
    sig = unit_sphere(n)
    v2 = V + 0.5 * ur[:, None] * sig
    w2 = V - 0.5 * ur[:, None] * sig
    dummy = rng.random(n) < theta
    v2[dummy] = v[dummy]
    w2[dummy] = w[dummy]
    return v2, w2


def run(theta, n, batches, ug, uh):
    """Returns per-batch tensors: A_out (both), A_out_g (the one from g), A_g, A_h."""
    out, outg, Ag, Ah = [], [], [], []
    u = 0.5 * (ug + uh)  # mean velocity of the outgoing gas
    for _ in range(batches):
        v = draw_g(n) + ug
        w = draw_h(n) + uh
        v2, w2 = collide(v, w, theta)
        both = np.concatenate([v2, w2])
        out.append(stress(both, u))
        outg.append(stress(v2, u))
        Ag.append(stress(v, ug))
        Ah.append(stress(w, uh))
    return map(np.array, (out, outg, Ag, Ah))


def score(pred, meas):
    """largest |mean difference| over its standard error, over the 6 components"""
    d = meas - pred
    m = d.mean(axis=0)
    se = d.std(axis=0, ddof=1) / np.sqrt(len(d))
    iu = np.triu_indices(3)
    return np.abs(m[iu]).max(), (np.abs(m[iu]) / se[iu]).max()


def fit_gamma(out, Ag, Ah):
    """least squares gamma in out = gamma (Ag+Ah), on batch means"""
    S = (Ag + Ah).mean(axis=0)
    O = out.mean(axis=0)
    return float((S * O).sum() / (S * S).sum())


n, batches = 400_000, 40
u0 = np.array([0.3, -0.2, 0.5])
print("pairs per case:", n * batches)
print("\n(1) one mean velocity, both outgoing particles: rule gamma=(1+theta)/4")
print(" theta  gamma_rule  gamma_fit   max|diff|   in errors | wrong rule 1/4: in errors | wrong (1+theta)/2-1/4: in errors")
for theta in [0.0, 0.2, 0.5, 0.8]:
    out, outg, Ag, Ah = run(theta, n, batches, u0, u0)
    gam = (1 + theta) / 4
    d, z = score(gam * (Ag + Ah), out)
    gfit = fit_gamma(out, Ag, Ah)
    _, zw1 = score(0.25 * (Ag + Ah), out)
    gw2 = (1 + 2 * theta) / 4  # a plausible wrong rule: dummy pairs pass on all, not half each
    _, zw2 = score(gw2 * (Ag + Ah), out)
    print(f" {theta:4.2f}   {gam:7.4f}    {gfit:8.5f}   {d:9.2e}   {z:6.2f}    |  {zw1:10.1f}             |  {zw2:10.1f}")

print("\n(2) control: two different mean velocities (g at u0+d, h at u0-d), theta=0.2")
dv = np.array([0.6, 0.0, -0.3])
out, outg, Ag, Ah = run(0.2, n, batches, u0 + dv, u0 - dv)
gam = 0.3
d, z = score(gam * (Ag + Ah), out)
print(f" rule gamma[A(g)+A(h)]: max|diff| {d:.4f}, {z:.1f} of its errors (must fail)")
# expected extra term: dummy pairs keep means u0+-d: traceless(dd) * theta ; true: 0
extra = 0.2 * traceless(np.outer(dv, dv))
d2, z2 = score(gam * (Ag + Ah) + extra, out)
print(f" rule + theta*traceless(d d): max|diff| {d2:.2e}, {z2:.2f} of its errors")

print("\n(3) the outgoing particle that came from g alone (one-sided), one mean velocity")
print(" theta   a_rule=(1+3theta)/4  b_rule=(1-theta)/4   in errors | symmetric rule on it: in errors")
for theta in [0.0, 0.5]:
    out, outg, Ag, Ah = run(theta, n, batches, u0, u0)
    a, b = (1 + 3 * theta) / 4, (1 - theta) / 4
    _, z = score(a * Ag + b * Ah, outg)
    _, zs = score((1 + theta) / 4 * (Ag + Ah), outg)
    print(f" {theta:4.2f}     {a:6.3f}               {b:6.3f}            {z:6.2f}    |   {zs:8.1f}")

print("\n(4) the stress of the solution: Nanbu steps of the particles' own stress rule")
print("    dA/ds = (2 gamma - 1) A is the rule with g=h=f; checked through (1) with g=h")
for theta in [0.0, 0.5]:
    outs, Afs = [], []
    for _ in range(batches):
        v = draw_g(n) + u0
        w = draw_g(n) + u0
        v2, w2 = collide(v, w, theta)
        outs.append(stress(np.concatenate([v2, w2]), u0))
        Afs.append(stress(np.concatenate([v, w]), u0))
    outs, Afs = np.array(outs), np.array(Afs)
    gam = (1 + theta) / 4
    d, z = score(2 * gam * Afs, outs)
    print(f" theta {theta:.1f}: A(G(f,f)) = 2 gamma A(f) = {2*gam:.3f} A(f): max|diff| {d:.2e}, {z:.2f} of its errors")
