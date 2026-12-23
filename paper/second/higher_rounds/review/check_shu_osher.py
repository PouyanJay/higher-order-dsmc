"""Check of the supporting statement: Shu-Osher form with nonnegative weights
gives A >= 0, b >= 0, and stages with b_j = 0 can be removed. numpy only."""
import numpy as np

rng = np.random.default_rng(7)
FAIL = []


def report(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    if not ok:
        FAIL.append(name)


def neumann(P):
    """(I - P)^(-1) for strictly lower triangular P, as a finite sum (keeps exact zeros)."""
    m = P.shape[0]
    S = np.eye(m)
    Q = np.eye(m)
    for _ in range(m):
        Q = Q @ P
        S = S + Q
    return S


def step(A, b, y, T, h):
    s = len(b)
    Fs = []
    for i in range(s):
        Y = y + h * sum(A[i, j] * Fs[j] for j in range(i)) if i else y.copy()
        Fs.append(np.einsum("kab,a,b->k", T, Y, Y) - Y)
    return y + h * sum(b[j] * Fs[j] for j in range(s))


def transitive(K):
    inc = (K > 0).astype(int)
    return bool(((inc @ inc > 0) <= (inc > 0)).all())


def examine(K):
    """Returns (signs ok, transitive, number of b=0 stages, removal safe, step difference)."""
    s = K.shape[0] - 1
    A, b = K[:s, :s], K[s, :s]
    signs = bool((K >= 0).all() and (K[:, s] == 0).all())
    keep = b > 0
    safe = bool((A[np.ix_(keep, ~keep)] == 0).all())
    n = 5
    T = rng.normal(size=(n, n, n)) / np.sqrt(n)
    y = rng.normal(size=n)
    full = step(A, b, y, T, 0.3)
    red = step(A[np.ix_(keep, keep)], b[keep], y, T, 0.3)
    return signs, transitive(K), int((~keep).sum()), safe, float(np.abs(full - red).max())


# 1. canonical form K = (I-P)^(-1) P / r
trials = 4000
with_zero = 0
bad = 0
worst = 0.0
for _ in range(trials):
    s = int(rng.integers(3, 9))
    P = np.tril(rng.uniform(0, 1, (s + 1, s + 1)), -1) * (rng.uniform(size=(s + 1, s + 1)) < 0.35)
    r = rng.uniform(0.2, 3)
    K = neumann(P) @ P / r
    signs, tr, nz, safe, diff = examine(K)
    with_zero += nz > 0
    worst = max(worst, diff)
    if not (signs and tr and safe and diff < 1e-12):
        bad += 1
report("canonical form: K >= 0, incidence transitive, b=0 stages feed no b>0 stage, same step after removal",
       bad == 0, f"{bad} bad of {trials}; {with_zero} trials had a stage with b_j = 0; largest step difference {worst:.1e}")

# 2. general form Y = alpha Y + h beta F(Y), beta_ij > 0 only where alpha_ij > 0
bad = 0
with_zero = 0
worst = 0.0
for _ in range(trials):
    s = int(rng.integers(3, 9))
    mask = np.tril(rng.uniform(size=(s + 1, s + 1)) < 0.4, -1)
    alpha = rng.uniform(0.1, 1, (s + 1, s + 1)) * mask
    beta = rng.uniform(0.1, 1, (s + 1, s + 1)) * mask * (rng.uniform(size=(s + 1, s + 1)) < 0.7)
    K = neumann(alpha) @ beta
    signs, tr, nz, safe, diff = examine(K)
    with_zero += nz > 0
    worst = max(worst, diff)
    if not (signs and tr and safe and diff < 1e-12):
        bad += 1
report("general form with pattern(beta) inside pattern(alpha): same four properties",
       bad == 0, f"{bad} bad of {trials}; {with_zero} trials had a stage with b_j = 0; largest step difference {worst:.1e}")

# 3. controls: the removal statement is false without the Shu-Osher structure
K = np.array([[0, 0, 0], [0.5, 0, 0], [0, 1.0, 0]])  # explicit midpoint: A >= 0, b = (0, 1)
signs, tr, nz, safe, diff = examine(K)
report("control: explicit midpoint (A >= 0, b >= 0, b_1 = 0) is caught: not transitive, removal changes the step",
       signs and (not tr) and (not safe) and diff > 1e-3,
       f"signs ok {signs}, transitive {tr}, removal safe {safe}, step difference {diff:.2e}")
bad = 0
for _ in range(trials):
    s = int(rng.integers(3, 9))
    alpha = rng.uniform(0.1, 1, (s + 1, s + 1)) * np.tril(rng.uniform(size=(s + 1, s + 1)) < 0.4, -1)
    beta = rng.uniform(0.1, 1, (s + 1, s + 1)) * np.tril(rng.uniform(size=(s + 1, s + 1)) < 0.4, -1)
    K = neumann(alpha) @ beta
    signs, tr, nz, safe, diff = examine(K)
    if not (tr and safe and diff < 1e-12):
        bad += 1
report("control: beta outside the pattern of alpha (ratio zero) breaks the properties in some trials",
       bad > 0, f"{bad} of {trials} trials broke them")

print()
print("ALL PASS" if not FAIL else f"FAILED: {FAIL}")
