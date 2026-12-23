"""Fixed scattering angle chi, no dummy collisions, Maxwell molecules (every pair collides).

Claim of the remark: A(G(g,h)) = gamma [A(g)+A(h)], gamma = (1/4)(1 + P_2(cos chi)),
for the symmetric G (both outgoing particles together).
Also measured: the outgoing particle that came from g alone, for which my own
derivation gives a A(g) + b A(h) with
  a = (1+cos chi)^2/4 - sin^2(chi)/8,  b = (1-cos chi)^2/4 - sin^2(chi)/8.
Controls: wrong rules gamma = 1/4 (isotropic) and gamma = (1/4)(1 + cos chi) (P_1 in place of P_2).
"""
import numpy as np

rng = np.random.default_rng(7)


def traceless(P):
    return P - np.trace(P) / 3.0 * np.eye(3)


def stress(v):
    return traceless(v.T @ v / len(v))


def draw_g(n):
    x = rng.exponential(1.0, size=(n, 3)) - 1.0
    x *= np.array([1.6, 0.9, 0.5])
    th = 0.7
    Rm = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
    return x @ Rm.T


def draw_h(n):
    s = rng.choice([-1.0, 1.0], size=n)
    axis = np.array([0.2, 0.5, 1.0])
    axis /= np.linalg.norm(axis)
    return s[:, None] * 1.3 * axis + rng.uniform(-1, 1, size=(n, 3)) * np.array([0.4, 1.1, 0.7])


def perp_unit(e):
    """uniform unit vector perpendicular to each row of unit vectors e"""
    n = len(e)
    r = rng.normal(size=(n, 3))
    r -= (r * e).sum(axis=1)[:, None] * e
    r /= np.linalg.norm(r, axis=1)[:, None]
    return r


def collide(v, w, coschi):
    V = 0.5 * (v + w)
    u = v - w
    ur = np.linalg.norm(u, axis=1)
    e = u / ur[:, None]
    nperp = perp_unit(e)
    sinchi = np.sqrt(np.maximum(0.0, 1 - coschi ** 2))
    sig = coschi[:, None] * e + sinchi[:, None] * nperp
    return V + 0.5 * ur[:, None] * sig, V - 0.5 * ur[:, None] * sig


def score(pred, meas):
    d = meas - pred
    m = d.mean(axis=0)
    se = d.std(axis=0, ddof=1) / np.sqrt(len(d))
    iu = np.triu_indices(3)
    return np.abs(m[iu]).max(), (np.abs(m[iu]) / se[iu]).max()


def fit(out, Ag, Ah):
    S = (Ag + Ah).mean(axis=0)
    O = out.mean(axis=0)
    return float((S * O).sum() / (S * S).sum())


def fit2(outg, Ag, Ah):
    """least squares (a,b) in outg = a Ag + b Ah on batch means"""
    iu = np.triu_indices(3)
    X = np.stack([Ag.mean(0)[iu], Ah.mean(0)[iu]], axis=1)
    y = outg.mean(0)[iu]
    sol, *_ = np.linalg.lstsq(X, y, rcond=None)
    return sol


def experiment(cos_sampler, n=400_000, batches=30):
    out, outg, Ag, Ah = [], [], [], []
    for _ in range(batches):
        v, w = draw_g(n), draw_h(n)
        v2, w2 = collide(v, w, cos_sampler(n))
        out.append(stress(np.concatenate([v2, w2])))
        outg.append(stress(v2))
        Ag.append(stress(v))
        Ah.append(stress(w))
    return map(np.array, (out, outg, Ag, Ah))


print("fixed angle chi; 12 million pairs each")
print(" chi   gamma=(1+P2)/4  gamma_fit  in errors | wrong 1/4: in errors | wrong (1+cos)/4: in errors || one-sided a,b rule  fit a, b      in errors | symmetric rule on one particle: in errors")
for deg in [0, 30, 60, 90, 120, 150, 180]:
    chi = np.deg2rad(deg)
    c = np.cos(chi)
    out, outg, Ag, Ah = experiment(lambda n: np.full(n, c))
    P2 = 0.5 * (3 * c * c - 1)
    gam = 0.25 * (1 + P2)
    _, z = score(gam * (Ag + Ah), out)
    _, zw = score(0.25 * (Ag + Ah), out)
    _, zw1 = score(0.25 * (1 + c) * (Ag + Ah), out)
    a = (1 + c) ** 2 / 4 - (1 - c * c) / 8
    b = (1 - c) ** 2 / 4 - (1 - c * c) / 8
    _, z1 = score(a * Ag + b * Ah, outg)
    _, zs = score(gam * (Ag + Ah), outg)
    fa, fb = fit2(outg, Ag, Ah)
    print(f" {deg:3d}   {gam:7.4f}        {fit(out, Ag, Ah):8.5f}   {z:5.2f}    | {zw:9.1f}           | {zw1:9.1f}                 || {a:7.4f} {b:7.4f}   {fa:8.5f} {fb:8.5f}   {z1:5.2f}   | {zs:9.1f}")

print("\na law of scattering: cos chi drawn from a density on [-1,1]")
for name, sampler, meanP2 in [
    ("isotropic (cos uniform)", lambda n: rng.uniform(-1, 1, n), 0.0),
    ("forward peaked, cos = 1 - 2 U^3", lambda n: 1 - 2 * rng.random(n) ** 3, None),
    ("cos = +-1/sqrt(3) (P2 = 0, not isotropic)", lambda n: rng.choice([-1.0, 1.0], n) / np.sqrt(3), 0.0),
]:
    if meanP2 is None:
        cc = sampler(4_000_000)
        meanP2 = float(np.mean(0.5 * (3 * cc * cc - 1)))
        # exact: E[(1-2U^3)^2] = 1 - 4/4 + 4/7 = 4/7 -> P2 = (3*4/7 - 1)/2 = 5/14
        print(f"   (mean P2 sampled {meanP2:.5f}, exact 5/14 = {5/14:.5f})")
        meanP2 = 5 / 14
    out, outg, Ag, Ah = experiment(sampler)
    gam = 0.25 * (1 + meanP2)
    _, z = score(gam * (Ag + Ah), out)
    print(f" {name:45s} gamma rule {gam:.5f}, fit {fit(out, Ag, Ah):.5f}, {z:.2f} of its errors")

print("\nrange of gamma = 1/8 + (3/8) cos^2 chi over chi:", 1 / 8, "at 90 degrees to", 1 / 2, "at 0 and 180 degrees")
