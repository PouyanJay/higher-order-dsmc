"""In which state dimensions does order 7 for quadratic F force the single
combination used in the proof,  Phi(T1) - 4 Phi(T2) + 4 Phi(T3) = 0 ?

The h^7 error is  sum_t delta(t)/sigma(t) F(t)(y),  delta = Phi - 1/gamma, over
the 23 trees with at most two children. Order 7 forces u.delta = 0 exactly when
u (as a row) lies in the row space of M diag(1/sigma), M = matrix of the
differentials over many (F, y) samples. numpy only.
"""
import numpy as np

from trees import T1, T2, T3, Field, maxdeg, sigma, trees

rng = np.random.default_rng(99)
bt = [t for t in trees(7) if maxdeg(t) <= 2]
sig = np.array([sigma(t) for t in bt], dtype=float)
u = np.zeros(len(bt))
u[bt.index(T1)], u[bt.index(T2)], u[bt.index(T3)] = 1.0, -4.0, 4.0
print("sigma(T1), sigma(T2), sigma(T3) =", sigma(T1), sigma(T2), sigma(T3))


def analyse(n, make_T, make_y, samples):
    rows = []
    for _ in range(samples):
        f = Field(make_T(n))
        y = make_y(n)
        rows.append(np.stack([f.eldiff(t, y) for t in bt], axis=1))
    M = np.concatenate(rows, axis=0) / sig[None, :]
    norms = np.linalg.norm(M, axis=0)
    W = M / norms
    U, sv, Vt = np.linalg.svd(W, full_matrices=False)
    rank = int((sv > 1e-8 * sv[0]).sum())
    gap_in = sv[rank - 1] / sv[0]
    gap_out = sv[rank] / sv[0] if rank < len(sv) else 0.0
    V = Vt[:rank].T
    out = []
    for vec in (u, np.eye(len(bt))[bt.index(T1)], np.eye(len(bt))[bt.index(T2)], np.eye(len(bt))[bt.index(T3)]):
        v = vec / norms
        res = np.linalg.norm(v - V @ (V.T @ v)) / np.linalg.norm(v)
        out.append(res)
    return rank, gap_in, gap_out, out


def generic_T(n):
    return rng.normal(size=(n, n, n)) / np.sqrt(n)


def generic_y(n):
    return rng.normal(size=n)


def kernel_T(n):
    K = rng.uniform(0, 1, (n, n, n))
    K = K + K.transpose(0, 2, 1)
    return K / K.sum(axis=0, keepdims=True)


def simplex_y(n):
    y = rng.uniform(0.2, 1, n)
    return y / y.sum()


for label, mk_T, mk_y, dims in (("generic F = B(y,y) - y", generic_T, generic_y, range(1, 8)),
                                ("mass-conserving nonnegative kernel on the simplex", kernel_T, simplex_y, range(2, 9))):
    print()
    print(label)
    print("  dim  rank(of 23)  last kept sv   first dropped sv   relative distance from the row space of: combination, T1, T2, T3")
    for n in dims:
        rank, gi, go, res = analyse(n, mk_T, mk_y, max(60, 240 // n))
        forced = "combination FORCED" if res[0] < 1e-6 else "combination NOT forced"
        print(f"  {n:>3}  {rank:>5}        {gi:.2e}       {go:.2e}          "
              f"{res[0]:.2e}  {res[1]:.2e}  {res[2]:.2e}  {res[3]:.2e}   {forced}")
