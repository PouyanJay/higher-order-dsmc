"""(1) single gas test again with more moments and starts, and K = 4 without M.
(2) one-sided rounds (the two outgoing particles of a pair kept apart), with dummy collisions:
    Q(g,h) has the stress a A(g) + b A(h), a=(1+3 theta)/4, b=(1-theta)/4 (measured in sim_pairs.py).
    Are the Taylor factors ((theta-1)/2)^k / k! in the span of the histories of depth <= K ?
"""
from itertools import combinations_with_replacement, product
from math import factorial
import numpy as np
rng = np.random.default_rng(5)

def run_single(N, S, Ks, with_M):
    def Gm(z, w):
        out = np.empty_like(z)
        for n in range(N + 1):
            out[:, n] = sum(z[:, k] * w[:, n - k] for k in range(n + 1)) / (n + 1)
        return out
    z = np.ones((S, N + 1)); z[:, 2:] = rng.uniform(0.3, 2.5, size=(S, N - 1))
    M = np.ones((S, N + 1))
    f = [z]
    for j in range(max(Ks) + 1):
        f.append(sum(Gm(f[l], f[j - l]) for l in range(j + 1)) / (j + 1))
    leaves = [z, M] if with_M else [z]
    for K in Ks:
        seen = list(leaves)
        for _ in range(K):
            seen = list(leaves) + [Gm(seen[a], seen[b]) for a, b in combinations_with_replacement(range(len(seen)), 2)]
        A = np.stack([c[:, 2:].ravel() for c in seen], axis=1)
        sc = np.linalg.norm(A, axis=0); A = A / sc
        out = []
        for y in (f[K], f[K + 1]):
            b = y[:, 2:].ravel()
            sol, *_ = np.linalg.lstsq(A, b, rcond=None)
            out.append(np.linalg.norm(A @ sol - b) / np.linalg.norm(b))
        print(f"  N={N} S={S} leaves {'f,M' if with_M else 'f'}: K={K}, histories {len(seen)}, rows {A.shape[0]}, rank {np.linalg.matrix_rank(A, tol=1e-10)}: residual f_K {out[0]:.1e}, f_(K+1) {out[1]:.3e}")

print("(1) one gas, radial moments: is the group K+1 in the span of the histories of depth <= K ?")
run_single(12, 120, [1, 2, 3, 4], False)
run_single(12, 120, [1, 2, 3], True)

print("\n(2) one-sided rounds with dummy collisions, polynomials in theta")
th = np.linspace(0.0, 0.9, 19)
a, b = (1 + 3 * th) / 4, (1 - th) / 4
for K in [1, 2, 3]:
    seen = [np.ones_like(th), np.zeros_like(th)]
    leaves = list(seen)
    for _ in range(K):
        seen = leaves + [a * seen[i] + b * seen[j] for i, j in product(range(len(seen)), repeat=2)]
    A = np.stack(seen, axis=1)
    res = []
    for k in (K, K + 1):
        y = ((th - 1) / 2) ** k / factorial(k)
        sol, *_ = np.linalg.lstsq(A, y, rcond=None)
        res.append(np.linalg.norm(A @ sol - y) / np.linalg.norm(y))
    print(f"  K={K}: histories {A.shape[1]}, rank {np.linalg.matrix_rank(A, tol=1e-10)} (K+1 = {K+1}); relative residual for k=K: {res[0]:.1e}, for k=K+1: {res[1]:.3e}")
