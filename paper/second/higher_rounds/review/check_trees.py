"""Checks of the tree facts used in the order-7 claim. numpy only."""
from fractions import Fraction

import numpy as np
from numpy.polynomial import legendre, polynomial as P

from trees import (T1, T2, T3, Field, exact_series, gamma, maxdeg, phi,
                   phivec, rk_series, sigma, size, trees)

rng = np.random.default_rng(20261219)
FAIL = []


def report(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    if not ok:
        FAIL.append(name)


# A. counts
counts = [len(trees(n)) for n in range(1, 8)]
bcounts = [sum(1 for t in trees(n) if maxdeg(t) <= 2) for n in range(1, 8)]
report("A counts of rooted trees n=1..7", counts == [1, 1, 2, 4, 9, 20, 48], counts)
report("A counts with at most two children", bcounts == [1, 1, 2, 3, 6, 11, 23], bcounts)

# B. the three trees
for name, t, g in (("T1", T1, 63), ("T2", T2, 126), ("T3", T3, 252)):
    report(f"B {name} size, max children, density",
           size(t) == 7 and maxdeg(t) == 2 and gamma(t) == g and t in trees(7),
           f"size {size(t)}, maxdeg {maxdeg(t)}, gamma {gamma(t)} (claimed {g})")
ident = Fraction(1, gamma(T1)) - 4 * Fraction(1, gamma(T2)) + 4 * Fraction(1, gamma(T3))
report("B 1/g(T1) - 4/g(T2) + 4/g(T3) exactly zero", ident == 0, ident)

s = 7
A = np.tril(rng.uniform(0, 1, (s, s)), -1)
b = rng.uniform(0.1, 1, s)
c = A @ np.ones(s)
p = A @ (c * c)
q = A @ (A @ c)
w = [b @ (p * p), b @ (p * q), b @ (q * q)]
r = [phi(T1, A, b), phi(T2, A, b), phi(T3, A, b)]
err = max(abs(x - y) for x, y in zip(w, r))
report("B weights b.p^2, b.pq, b.q^2 equal the recursive definition", err < 1e-12, f"max diff {err:.2e}")
# control: the wrong pairing must be rejected
err_wrong = abs(b @ (q * q) - phi(T2, A, b))
report("B control: b.q^2 is NOT the weight of T2", err_wrong > 1e-6, f"diff {err_wrong:.2e}")
sq = b @ (p - 2 * q) ** 2
report("B sum b (p-2q)^2 = Phi(T1) - 4 Phi(T2) + 4 Phi(T3)", abs(sq - (r[0] - 4 * r[1] + 4 * r[2])) < 1e-12,
       f"{sq:.12f}")


# C. Gauss collocation as an outside check of the densities
def gauss(s):
    x, wts = legendre.leggauss(s)
    c = (x + 1) / 2
    b = wts / 2
    A = np.zeros((s, s))
    for j in range(s):
        num = np.array([1.0])
        den = 1.0
        for k in range(s):
            if k != j:
                num = P.polymul(num, np.array([-c[k], 1.0]))
                den *= c[j] - c[k]
        integ = P.polyint(num / den)
        for i in range(s):
            A[i, j] = P.polyval(c[i], integ)
    return A, b


A4, b4 = gauss(4)
dev = max(abs(phi(t, A4, b4) * gamma(t) - 1) for n in range(1, 9) for t in trees(n))
report("C Gauss 4 stages (order 8): Phi*gamma = 1 on all trees up to 8 vertices", dev < 1e-10, f"max dev {dev:.2e}")
for name, t in (("T1", T1), ("T2", T2), ("T3", T3)):
    print(f"      Gauss4 Phi({name}) = {phi(t, A4, b4):.15f}, 1/gamma = {1 / gamma(t):.15f}")
A3, b3 = gauss(3)
dev6 = max(abs(phi(t, A3, b3) * gamma(t) - 1) for n in range(1, 7) for t in trees(n))
dev7 = max(abs(phi(t, A3, b3) * gamma(t) - 1) for t in trees(7))
report("C control: Gauss 3 stages (order 6) passes to 6", dev6 < 1e-10, f"max dev {dev6:.2e}")
report("C control: Gauss 3 stages fails at 7 vertices", dev7 > 1e-3, f"max dev {dev7:.2e}")
d3 = [abs(phi(t, A3, b3) * gamma(t) - 1) for t in (T1, T2, T3)]
print(f"      Gauss3 deviations on T1,T2,T3: {d3[0]:.3e} {d3[1]:.3e} {d3[2]:.3e}")
# control: a wrong density for T2 (say 63) must be rejected by Gauss 4
report("C control: density 63 for T2 rejected by Gauss 4", abs(phi(T2, A4, b4) * 63 - 1) > 1e-3,
       f"dev {abs(phi(T2, A4, b4) * 63 - 1):.2e}")


# D. Taylor coefficients: quadratic field, trees with a 3-child vertex contribute nothing
def tree_sums(field, y0, A, b, only_binary):
    num = np.zeros((8, field.n))
    exa = np.zeros((8, field.n))
    for n in range(1, 8):
        for t in trees(n):
            if only_binary and maxdeg(t) > 2:
                continue
            Ft = field.eldiff(t, y0)
            num[n] += phi(t, A, b) / sigma(t) * Ft
            exa[n] += Ft / (gamma(t) * sigma(t))
    return num, exa


n = 6
s = 9
A = np.tril(rng.uniform(-1, 1, (s, s)), -1)
b = rng.uniform(-1, 1, s)
y0 = rng.normal(size=n)
Tq = rng.normal(size=(n, n, n)) / np.sqrt(n)
Cc = rng.normal(size=(n, n, n, n)) / n

quad = Field(Tq)
ser = rk_series(A, b, y0, quad, 7)
exs = exact_series(y0, quad, 7)
num_b, exa_b = tree_sums(quad, y0, A, b, True)
scale = np.abs(ser[7]).max()
e_num = np.abs(ser[1:] - num_b[1:]).max() / scale
e_exa = np.abs(exs[1:] - exa_b[1:]).max() / np.abs(exs[7]).max()
report("D quadratic F: RK Taylor coeffs h^1..h^7 = sum over binary trees only", e_num < 1e-9, f"rel err {e_num:.2e}")
report("D quadratic F: exact Taylor coeffs h^1..h^7 = sum over binary trees only", e_exa < 1e-9, f"rel err {e_exa:.2e}")
nb = max(np.abs(quad.eldiff(t, y0)).max() for t in trees(7) if maxdeg(t) > 2)
report("D quadratic F: all 25 non-binary 7-vertex differentials vanish", nb == 0.0, f"max abs {nb:.2e}")

cub = Field(Tq, Cc)
ser_c = rk_series(A, b, y0, cub, 7)
num_cb, _ = tree_sums(cub, y0, A, b, True)
num_ca, exa_ca = tree_sums(cub, y0, A, b, False)
scale_c = np.abs(ser_c[7]).max()
e_cb = np.abs(ser_c[7] - num_cb[7]).max() / scale_c
e_ca = np.abs(ser_c[1:] - num_ca[1:]).max() / scale_c
report("D control (cubic F): binary trees alone do NOT give the h^7 coefficient", e_cb > 1e-3, f"rel err {e_cb:.2e}")
report("D control (cubic F): all 48 trees do", e_ca < 1e-9, f"rel err {e_ca:.2e}")

# D2. changing Phi(T1) alone changes the h^7 error term: its differential is non-zero
for name, t in (("T1", T1), ("T2", T2), ("T3", T3)):
    v = quad.eldiff(t, y0)
    report(f"D differential of {name} non-zero for the random quadratic F", np.abs(v).max() > 1e-6,
           f"max abs {np.abs(v).max():.3e}")


# E. independence of the 23 binary differentials (so each condition is needed)
def rank_test(make_T, make_y, samples, label, expect=23):
    bt = [t for t in trees(7) if maxdeg(t) <= 2]
    rows = []
    for _ in range(samples):
        f = Field(make_T())
        y = make_y()
        rows.append(np.stack([f.eldiff(t, y) for t in bt], axis=1))
    M = np.concatenate(rows, axis=0)
    norms = np.linalg.norm(M, axis=0)
    M = M / np.where(norms > 0, norms, 1.0)
    sv = np.linalg.svd(M, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    if expect != 23:
        report(f"E {label}", rank == expect, f"rank {rank} (expected {expect})")
        return rank
    res = []
    for t in (T1, T2, T3):
        k = bt.index(t)
        others = np.delete(M, k, axis=1)
        coef = np.linalg.lstsq(others, M[:, k], rcond=None)[0]
        res.append(np.linalg.norm(M[:, k] - others @ coef))
    report(f"E {label}: rank of the 23 binary differentials", rank == 23,
           f"rank {rank}, shape {M.shape}, smallest/largest singular value {sv[-1] / sv[0]:.2e}; "
           f"distance of T1,T2,T3 (unit columns) from span of the other 22: {res[0]:.2e} {res[1]:.2e} {res[2]:.2e}")
    return rank


rank_test(lambda: rng.normal(size=(n, n, n)) / np.sqrt(n), lambda: rng.normal(size=n), 8,
          "generic F = B(y,y) - y, dim 6")
# control: one sample only has 6 rows, so rank 23 is impossible and the test must say so
bt = [t for t in trees(7) if maxdeg(t) <= 2]
f1 = Field(Tq)
M1 = np.stack([f1.eldiff(t, y0) for t in bt], axis=1)
r1 = np.linalg.matrix_rank(M1)
report("E control: a single 6-dim sample cannot reach rank 23", r1 == 6, f"rank {r1}")


# control: a linear F (B = 0) keeps only the chain, so the same test must report rank 1
rank_test(lambda: np.zeros((n, n, n)), lambda: rng.normal(size=n), 8,
          "control: linear F gives rank 1, not 23", expect=1)
for seed_rep in range(3):
    rank_test(lambda: rng.normal(size=(n, n, n)) / np.sqrt(n), lambda: rng.normal(size=n), 20,
              f"generic F, 20 samples, repeat {seed_rep}")


def kernel_T():
    # mass-conserving collision-like kernel: K^k_ij >= 0, symmetric in ij, sum_k K^k_ij = 1
    K = rng.uniform(0, 1, (n, n, n))
    K = K + K.transpose(0, 2, 1)
    return K / K.sum(axis=0, keepdims=True)


def simplex_y():
    y = rng.uniform(0.2, 1, n)
    return y / y.sum()


rank_test(kernel_T, simplex_y, 12, "extra: mass-conserving nonnegative kernel on the simplex, dim 6")

print()
print("ALL PASS" if not FAIL else f"FAILED: {FAIL}")
