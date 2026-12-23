"""Try to break the order-7 claim: minimise  N = sum_i b_i (p_i - 2 q_i)^2
over A >= 0 strictly lower triangular, b >= eps, sum b = 1, b.(A c) = 1/6.

N is homogeneous of degree 6 in A and D = b.(A c) of degree 2, so after the
scaling that makes D = 1/6 the value is J = N / (6 D)^3. J is what is minimised.

Variant "free":    no bound on A (exactly the problem as posed).
Variant "bounded": the scaled method has every abscissa c_i <= 1.
numpy only; gradients by the complex step; a plain BFGS.
"""
import sys
import time
from multiprocessing import Pool

import numpy as np


def unpack(X, s, eps, bounded):
    """X: (B, n) possibly complex. Returns A (B,s,s), b (B,s)."""
    m = s * (s - 1) // 2
    I, Jx = np.tril_indices(s, -1)
    B = X.shape[0]
    A = np.zeros((B, s, s), dtype=X.dtype)
    A[:, I, Jx] = X[:, :m] ** 2
    beta = X[:, m:m + s]
    e = np.exp(beta - beta.real.max(axis=1, keepdims=True))
    b = eps + (1 - s * eps) * e / e.sum(axis=1, keepdims=True)
    if bounded:
        gam = X[:, m + s:m + 2 * s]
        rows = A.sum(axis=2, keepdims=True)
        A = A / (rows + 1e-30) * (np.sin(gam) ** 2)[:, :, None]
    return A, b


def parts(A, b):
    c = A.sum(axis=2)
    Ac = np.einsum("bij,bj->bi", A, c)
    d = c * c - 2 * Ac
    w = np.einsum("bij,bj->bi", A, d)
    N = (b * w * w).sum(axis=1)
    D = (b * Ac).sum(axis=1)
    return c, Ac, d, w, N, D


def objective(X, s, eps, bounded, mu):
    A, b = unpack(X, s, eps, bounded)
    c, Ac, d, w, N, D = parts(A, b)
    f = np.log(N) - 3 * np.log(6 * D)
    if bounded:
        # the scaling factor (6D)^(-1/2) must not exceed 1, i.e. 6 D >= 1
        short = 1 - 6 * D
        f = f + mu * np.where(short.real > 0, short * short, 0)
    return f


def value_and_grad(x, args):
    n = x.size
    h = 1e-30
    X = np.tile(x.astype(complex), (n + 1, 1))
    X[np.arange(1, n + 1), np.arange(n)] += 1j * h
    f = objective(X, *args)
    return f[0].real, f[1:].imag / h


def value(x, args):
    return objective(x[None, :].astype(complex), *args)[0].real


def bfgs(x, args, maxit, floor):
    n = x.size
    fx, g = value_and_grad(x, args)
    H = np.eye(n)
    for it in range(maxit):
        if not np.isfinite(fx) or fx < floor:
            break
        p = -H @ g
        slope = p @ g
        if slope > -1e-14 * np.linalg.norm(p) * np.linalg.norm(g):
            H = np.eye(n)
            p = -g
            slope = p @ g
        t = 1.0
        ok = False
        while t > 1e-16:
            xn = x + t * p
            fn = value(xn, args)
            if np.isfinite(fn) and fn <= fx + 1e-4 * t * slope:
                ok = True
                break
            t *= 0.5
        if not ok:
            break
        fn, gn = value_and_grad(xn, args)
        sv, yv = xn - x, gn - g
        sy = sv @ yv
        if sy > 1e-12 * np.linalg.norm(sv) * np.linalg.norm(yv):
            rho = 1.0 / sy
            V = np.eye(n) - rho * np.outer(sv, yv)
            H = V @ H @ V.T + rho * np.outer(sv, sv)
        x, fx, g = xn, fn, gn
        if np.linalg.norm(g) < 1e-9:
            break
    return x, fx


def scaled(x, s, eps, bounded):
    """The method after scaling so that b.(A c) = 1/6 exactly."""
    A, b = unpack(x[None, :].astype(float), s, eps, bounded)
    c, Ac, d, w, N, D = parts(A, b)
    lam = (6 * D[0]) ** -0.5
    A = lam * A[0]
    b = b[0]
    c, Ac, d, w, N, D = (v[0] for v in parts(A[None], b[None]))
    return A, b, c, Ac, d, w, N, D


def run(job):
    s, eps, bounded, starts, seed = job
    rng = np.random.default_rng(seed)
    m = s * (s - 1) // 2
    n = m + s + (s if bounded else 0)
    best = None
    vals = []
    for k in range(starts):
        x = np.concatenate([rng.uniform(0.1, 1.2, m), rng.normal(0, 1.0, s)])
        if bounded:
            x = np.concatenate([x, rng.uniform(0.3, 1.4, s)])
        if bounded:
            for mu in (1e2, 1e4, 1e6, 1e8):
                x, fx = bfgs(x, (s, eps, bounded, mu), 250, -200.0)
        else:
            x, fx = bfgs(x, (s, eps, bounded, 0.0), 600, -90.0)
        A, b, c, Ac, d, w, N, D = scaled(x, s, eps, bounded)
        vals.append(N)
        if best is None or N < best[0]:
            best = (N, A, b, c, Ac, d, w, D)
    return job, best, np.array(vals)


def describe(best, eps):
    N, A, b, c, Ac, d, w, D = best
    s = len(b)
    tol = 1e-7
    Z = c <= tol
    S1 = (~Z) & np.array([all((A[i, j] <= tol) or Z[j] for j in range(s)) for i in range(s)])
    other = ~(Z | S1)
    kinds = ["Z" if Z[i] else "S1" if S1[i] else "--" for i in range(s)]
    contrib = b * w * w
    first = int(np.argmax(other)) if other.any() else -1
    pos = A[A > 1e-12]
    lines = [f"      scaled: b.(Ac) = {D:.12f}, max A = {A.max():.3e}, smallest A entry above 1e-12 = {pos.min():.3e}, "
             f"max c = {c.max():.6f}"]
    lines.append("      stage  kind   b_i        c_i        (Ac)_i     d_i         (Ad)_i      b_i (Ad)_i^2")
    for i in range(s):
        lines.append(f"      {i + 1:>3}    {kinds[i]:<3}  {b[i]:.3e}  {c[i]:.3e}  {Ac[i]:.3e}  {d[i]:+.3e}  {w[i]:+.3e}  {contrib[i]:.3e}")
    if first >= 0:
        lines.append(f"      first stage in neither set: {first + 1}, b = {b[first]:.3e} (eps = {eps:g}), "
                     f"(Ad) = {w[first]:.3e}, share of N = {contrib[first] / N:.3f}")
    return "\n".join(lines)


if __name__ == "__main__":
    t0 = time.time()
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    jobs = []
    seed = 1000
    free_s = (3, 4, 6) if quick else (3, 4, 5, 6, 7, 8)
    for s in free_s:
        seed += 1
        jobs.append((s, 1e-2, False, 3 if quick else 10, seed))
    bounded_s = (3, 4) if quick else (3, 4, 5, 6, 8)
    bounded_eps = (1e-2, 1e-3) if quick else (5e-2, 1e-2, 1e-3, 1e-4)
    for s in bounded_s:
        for eps in bounded_eps:
            seed += 1
            jobs.append((s, eps, True, 3 if quick else 14, seed))
    with Pool(8) as pool:
        results = pool.map(run, jobs, chunksize=1)

    print("FREE variant (no bound on A), b_i >= 1e-2: smallest N after scaling to b.(Ac) = 1/6")
    for job, best, vals in results:
        s, eps, bounded, starts, _ = job
        if bounded:
            continue
        print(f"  s = {s}: min N = {best[0]:.3e} over {starts} starts (median {np.median(vals):.3e}, max {vals.max():.3e}); "
              f"max A = {best[1].max():.3e}, min b = {best[2].min():.3e}")
    for job, best, vals in results:
        if not job[2] and job[0] == 4:
            print("  detail of the best s = 4 run:")
            print(describe(best, job[1]))

    print()
    print("BOUNDED variant (scaled method has all c_i <= 1): smallest N, and N / eps")
    for job, best, vals in results:
        s, eps, bounded, starts, _ = job
        if not bounded:
            continue
        N, A, b, c, Ac, d, w, D = best
        print(f"  s = {s}, eps = {eps:g}: min N = {N:.4e}, N/eps = {N / eps:.4e}, "
              f"(median over {starts} starts {np.median(vals):.2e}); max c = {c.max():.6f}, max A = {A.max():.4f}, "
              f"min b = {b.min():.3e}")
    for job, best, vals in results:
        if job[2] and job[0] in (4, 8) and job[1] == 1e-3:
            print(f"  detail of the best s = {job[0]}, eps = 1e-3 run:")
            print(describe(best, job[1]))
    print(f"\nwall time {time.time() - t0:.1f} s")
