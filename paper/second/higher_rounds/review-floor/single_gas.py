"""One gas only: Maxwell molecules that scatter evenly, NO dummy collisions.

Is a round for each order also forced inside this one gas, where the stress
gives a single gamma = 1/4 and the proof of the proposition says nothing?

Radial distributions, normalised even moments z_n (z_0 = z_1 = 1; equilibrium
has all z_n = 1). Bobylev / Krook and Wu: G(z,w)_n = (1/(n+1)) sum_k z_k w_(n-k).
The step of a scheme of the form is a sum of histories (trees) of depth <= K
with coefficients that depend on zeta alone. If it is right up to zeta^(m+1)
for all starts, the Taylor factors D_k = d^k f / ds^k (0), k <= m, must lie in
the span of the histories of depth <= K, as functions of the start.
Test: is D_(K+1) in that span? (least squares over random starts)
"""
from itertools import combinations_with_replacement
import numpy as np

rng = np.random.default_rng(3)
N = 9       # moments z_0..z_N
S = 60      # random starts


def Gm(z, w):
    """z, w: arrays (S, N+1)"""
    out = np.empty_like(z)
    for n in range(N + 1):
        out[:, n] = sum(z[:, k] * w[:, n - k] for k in range(n + 1)) / (n + 1)
    return out


def all_trees(K, leaves):
    seen = list(leaves)
    nl = len(leaves)
    for _ in range(K):
        new = [Gm(seen[a], seen[b]) for a, b in combinations_with_replacement(range(len(seen)), 2)]
        seen = list(leaves) + new
    return seen


def groups(z, m):
    f = [z]
    for j in range(m):
        f.append(sum(Gm(f[l], f[j - l]) for l in range(j + 1)) / (j + 1))
    return f


def cfac(m):
    c = np.zeros((m + 2, m + 2))
    c[0, 0] = 1
    for k in range(m + 1):
        for j in range(m + 1):
            c[k + 1, j] = (j * c[k, j - 1] if j >= 1 else 0) - (j + 1) * c[k, j]
    return c


def comb_tree(z, depth):
    t = z
    for _ in range(depth):
        t = Gm(t, z)
    return t


def resid(cols, y):
    A = np.stack([c[:, 2:].ravel() for c in cols], axis=1)
    b = y[:, 2:].ravel()
    # scale columns
    sc = np.linalg.norm(A, axis=0)
    sc[sc == 0] = 1
    sol, *_ = np.linalg.lstsq(A / sc, b, rcond=None)
    r = (A / sc) @ sol - b
    return np.linalg.norm(r) / np.linalg.norm(b), np.linalg.matrix_rank(A / sc, tol=1e-9)


z = np.ones((S, N + 1))
z[:, 2:] = rng.uniform(0.3, 2.5, size=(S, N - 1))
M = np.ones((S, N + 1))

# control of the moment rule: the exact rate of z_2 is 1/3, and the BKW mode is a solution
f = groups(z, 8)
c = cfac(8)
D = [sum(c[k, j] * f[j] for j in range(k + 1)) for k in range(8)]
print("control: D_1 of z_2 equals -(z_2-1)/3:", np.allclose(D[1][:, 2], -(z[:, 2] - 1) / 3))
print("control: D_2 of z_2 equals (z_2-1)/9:", np.allclose(D[2][:, 2], (z[:, 2] - 1) / 9))

print("\nrelative residual of the best fit by the histories of depth <= K (any coefficients); 1e-13 or so means 'in the span'")
print(" leaves   K  histories  rank | D_K (must be in) | D_(K+1)     | f_(K+1)     | comb of depth K+1")
for leaves, name in [([z], "f"), ([z, M], "f, M")]:
    for K in [1, 2, 3]:
        cols = all_trees(K, leaves)
        rK, rank = resid(cols, D[K])
        r1, _ = resid(cols, D[K + 1])
        r2, _ = resid(cols, f[K + 1])
        r3, _ = resid(cols, comb_tree(z, K + 1))
        print(f" {name:6s}   {K}   {len(cols):5d}   {rank:5d} | {rK:.1e}          | {r1:.3e}   | {r2:.3e}   | {r3:.3e}")

# the linearised rule near equilibrium: L = G(M, .) on the deviations z_n - 1, n >= 2
L = np.zeros((N - 1, N - 1))
for n in range(2, N + 1):
    for k in range(2, n + 1):
        L[n - 2, k - 2] = 1.0 / (n + 1)
ev = np.sort(np.linalg.eigvals(L).real)[::-1]
print("\nnear equilibrium, G(M, .) on the deviations of z_2..z_N has the eigenvalues", np.round(ev, 6))
print("1/(n+1), n=2..N:", np.round(1 / np.arange(3, N + 2), 6))
print("so in this ONE gas the linear rule q(G(M,h)) = gamma_n q(h) holds with", N - 1, "different gamma_n; rate 1-2 gamma_n = (n-1)/(n+1)")

# check the first-order statement tree(M + eps h) = M + eps sum_leaves L^depth h by finite differences
eps = 1e-6
h = np.zeros((1, N + 1)); h[0, 2:] = rng.normal(size=N - 1)
zz = np.ones((1, N + 1)) + eps * h
S_save = S
def Gm1(a, b):
    out = np.empty_like(a)
    for n in range(N + 1):
        out[:, n] = sum(a[:, k] * b[:, n - k] for k in range(n + 1)) / (n + 1)
    return out
t = Gm1(Gm1(zz, zz), zz)            # comb of depth 2: leaves at depth 2, 2, 1
lin = (2 * L @ L + L) @ h[0, 2:]
print("finite difference check of the linear rule on G(G(f,f),f):", np.allclose((t[0, 2:] - 1) / eps, lin, atol=1e-4))
