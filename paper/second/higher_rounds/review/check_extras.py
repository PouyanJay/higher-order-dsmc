"""Three small extras. numpy and fractions only.
1. An exact tableau with A >= 0, b >= 0 and one b_i = 0 for which steps (2)-(3)
   give no contradiction (so b > 0 cannot be dropped from the argument).
2. The moment matrix behind the argument, at orders 5, 6 and 7 (sanity that the
   argument does not forbid orders 5 or 6).
3. Control for the minimiser: with eps = 0 it must drive N to zero with A bounded.
"""
from fractions import Fraction as Fr

import numpy as np

from minimise import run
from trees import canon, gamma, maxdeg, size

FAIL = []


def report(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    if not ok:
        FAIL.append(name)


# 1. exact example
A = [[Fr(0)] * 4 for _ in range(4)]
A[1][0] = Fr(1, 2)
A[2][1] = Fr(1)
A[3][2] = Fr(1, 2)
b = [Fr(1, 3), Fr(1, 3), Fr(0), Fr(1, 3)]


def mv(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


c = mv(A, [Fr(1)] * 4)
Ac = mv(A, c)
d = [c[i] ** 2 - 2 * Ac[i] for i in range(4)]
Ad = mv(A, d)
p = mv(A, [x * x for x in c])
q = mv(A, Ac)
N = sum(b[i] * (p[i] - 2 * q[i]) ** 2 for i in range(4))
D = sum(b[i] * Ac[i] for i in range(4))
report("1 exact tableau with b_3 = 0: sum b = 1, b.(Ac) = 1/6, sum b (p-2q)^2 = 0",
       sum(b) == 1 and D == Fr(1, 6) and N == 0,
       f"c = {[str(x) for x in c]}, d = {[str(x) for x in d]}, Ad = {[str(x) for x in Ad]}, b.(Ac) = {D}, N = {N}")
report("1 the same tableau with b_3 > 0 (b = 1/4 each) has N > 0",
       sum(Fr(1, 4) * (p[i] - 2 * q[i]) ** 2 for i in range(4)) > 0,
       f"N = {sum(Fr(1, 4) * (p[i] - 2 * q[i]) ** 2 for i in range(4))}")

# 2. moment matrix  G_uv = 1/gamma(root with children u, v), u, v single-child stage functions
L = ()
subs = {"c": L, "Ac": (L,), "Ac2": (L, L), "A2c": ((L,),)}


def G(names, order):
    rows = []
    for u in names:
        row = []
        for v in names:
            t = canon((subs[u], subs[v]))
            assert maxdeg(t) <= 2
            row.append(Fr(1, gamma(t)) if size(t) <= order else None)
        rows.append(row)
    return rows


g5 = G(["c", "Ac"], 5)
det5 = g5[0][0] * g5[1][1] - g5[0][1] ** 2
report("2 order 5 or 6: squares available at the root use c and Ac only; their moment matrix is positive definite",
       all(x is not None for r in g5 for x in r) and g5[0][0] > 0 and det5 > 0,
       f"[[{g5[0][0]}, {g5[0][1]}], [{g5[1][0]}, {g5[1][1]}]], determinant {det5}")
g6 = G(["Ac2", "A2c"], 6)
report("2 order 6: the trees T1, T2, T3 are not available (7 vertices)", all(x is None for r in g6 for x in r), "all three need order 7")
g7 = G(["Ac2", "A2c"], 7)
det7 = g7[0][0] * g7[1][1] - g7[0][1] ** 2
report("2 order 7: moment matrix of A c^2 and A A c is singular, null vector (1, -2)",
       det7 == 0 and g7[0][0] - 2 * g7[0][1] == 0 and g7[1][0] - 2 * g7[1][1] == 0,
       f"[[{g7[0][0]}, {g7[0][1]}], [{g7[1][0]}, {g7[1][1]}]], determinant {det7}")
full = ["c", "Ac", "Ac2", "A2c"]
g7f = np.array([[float(x) for x in r] for r in G(full, 7)])
ev = np.linalg.eigvalsh(g7f)
report("2 order 7: the 4x4 moment matrix (c, Ac, Ac^2, A^2 c) is positive semidefinite with exactly one zero eigenvalue",
       ev[0] > -1e-15 and abs(ev[0]) < 1e-15 and ev[1] > 1e-6, f"eigenvalues {ev}")

# 3. minimiser control: eps = 0, bounded A. A zero exists in the closure, so N must collapse.
job, best, vals = run((4, 0.0, True, 6, 4242))
N, A_, b_, c_, Ac_, d_, w_, D_ = best
report("3 control: with eps = 0 and all c_i <= 1 the minimiser reaches N < 1e-25 with A bounded",
       N < 1e-25 and A_.max() <= 1.0001, f"min N = {N:.3e}, max A = {A_.max():.4f}, min b = {b_.min():.3e}, b = {np.array2string(b_, precision=3)}")
job, best, vals = run((4, 1e-2, True, 6, 4242))
report("3 same seed with eps = 1e-2 stays far from zero", best[0] > 1e-9, f"min N = {best[0]:.3e}")

print()
print("ALL PASS" if not FAIL else f"FAILED: {FAIL}")
