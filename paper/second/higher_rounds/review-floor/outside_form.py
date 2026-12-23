"""(A) The stress of the solution, by the collision process itself (Bird's way):
    N particles, N s / 2 meetings picked one after another, a share theta of them dummy.
    Claim: A(s) = A(0) exp(-(1 - 2 gamma) s), gamma = (1+theta)/4.
(B) A scheme in ONE round of separate pairs that is not of the form of the
    proposition: a pair meets r times in the round (r = 1, 2, ...) with the shares
    b_r = 2 exp(-zeta/2) (zeta/2)^r / r!, and b_0 = 2 exp(-zeta/2) - 1 is left alone.
    A pair has collided unless all its r meetings were dummy collisions.
    Its stress is exact for every theta. The shares depend on zeta alone and are
    not negative up to zeta = 2 ln 2.
"""
import numpy as np
from math import factorial

rng = np.random.default_rng(11)


def traceless(P):
    return P - np.trace(P) / 3.0 * np.eye(3)


def stress(v):
    w = v - v.mean(axis=0)
    return traceless(w.T @ w / len(w))


def unit_sphere(n):
    z = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(ph), r * np.sin(ph), z], axis=1)


def start(n):
    x = rng.exponential(1.0, size=(n, 3)) - 1.0
    return x * np.array([1.7, 0.8, 0.5])


def ratio(A1, A0):
    return float((A1 * A0).sum() / (A0 * A0).sum())


print("(A) the collision process, N = 200000, 12 runs: stress left at the time s, over exp(-(1-2gamma)s)")
print(" theta   s    measured          exp(-(1-theta)s/2)   in errors | wrong exp(-s/2): in errors")
N = 200_000
for theta in [0.0, 0.5]:
    for s in [1.0, 2.0]:
        rs = []
        for _ in range(12):
            v = start(N)
            A0 = stress(v)
            # sequential meetings in blocks; inside a block the pairs are made separate,
            # blocks are short (zeta = 0.01) so that this is the process to O(0.01) per unit time
            # -> use the exact process instead: Poisson number of meetings, one after another, vectorised in
            # chunks of pairs that are checked to be separate
            n_meet = rng.poisson(N * s / 2)
            done = 0
            while done < n_meet:
                m = min(2000, n_meet - done)
                i = rng.integers(0, N, m)
                j = rng.integers(0, N, m)
                # keep the longest prefix in which no particle appears twice
                idx = np.concatenate([i, j])
                _, first = np.unique(idx, return_index=True)
                seen = np.ones(2 * m, bool)
                seen[first] = False  # True where an index repeats an earlier one
                rep = np.where(seen[:m] | seen[m:] | (i == j))[0]
                cut = rep[0] if len(rep) else m
                if cut == 0:
                    if i[0] == j[0]:
                        done += 0  # a particle cannot meet itself: draw again
                        continue
                    cut = 1
                i, j = i[:cut], j[:cut]
                real = rng.random(cut) >= theta
                ii, jj = i[real], j[real]
                V = 0.5 * (v[ii] + v[jj])
                ur = np.linalg.norm(v[ii] - v[jj], axis=1)
                sg = unit_sphere(len(ii))
                v[ii] = V + 0.5 * ur[:, None] * sg
                v[jj] = V - 0.5 * ur[:, None] * sg
                done += cut
            rs.append(ratio(stress(v), A0))
        rs = np.array(rs)
        mean, se = rs.mean(), rs.std(ddof=1) / np.sqrt(len(rs))
        ex = np.exp(-(1 - theta) * s / 2)
        print(f" {theta:4.1f}  {s:3.1f}   {mean:.5f} +- {se:.5f}   {ex:.5f}            {abs(mean-ex)/se:5.2f}     | {abs(mean-np.exp(-s/2))/se:8.1f}")

print("\n(B) one round, a pair meets r times: stress left over A(f)")
print(" zeta  theta   algebra b0 + sum b_r (1+theta^r)/2    exact exp(-(1-theta)zeta/2)   particles (8 runs of 2 million)   in errors")
N = 2_000_000
for zeta in [0.5, 1.0]:
    b = [2 * np.exp(-zeta / 2) - 1] + [2 * np.exp(-zeta / 2) * (zeta / 2) ** r / factorial(r) for r in range(1, 40)]
    b = np.array(b)
    assert abs(b.sum() - 1) < 1e-12 and b.min() >= 0
    for theta in [0.0, 0.3, 0.7]:
        alg = b[0] + sum(b[r] * (1 + theta ** r) / 2 for r in range(1, 40))
        ex = np.exp(-(1 - theta) * zeta / 2)
        rs = []
        for _ in range(8):
            v = start(N)
            A0 = stress(v)
            perm = rng.permutation(N)
            n_pairs = int(round((1 - b[0]) * N / 2))
            i, j = perm[:n_pairs], perm[n_pairs:2 * n_pairs]
            r = rng.choice(np.arange(1, 40), size=n_pairs, p=b[1:] / b[1:].sum())
            real = rng.random(n_pairs) >= theta ** r
            ii, jj = i[real], j[real]
            V = 0.5 * (v[ii] + v[jj])
            ur = np.linalg.norm(v[ii] - v[jj], axis=1)
            sg = unit_sphere(len(ii))
            v[ii] = V + 0.5 * ur[:, None] * sg
            v[jj] = V - 0.5 * ur[:, None] * sg
            rs.append(ratio(stress(v), A0))
        rs = np.array(rs)
        mean, se = rs.mean(), rs.std(ddof=1) / np.sqrt(len(rs))
        print(f" {zeta:4.1f}  {theta:4.1f}    {alg:.10f}                       {ex:.10f}                {mean:.5f} +- {se:.5f}            {abs(mean-ex)/se:5.2f}")
print(" shares at zeta=1: left alone", round(float(2*np.exp(-0.5)-1), 4), ", meet once", round(float(2*np.exp(-0.5)*0.5), 4), ", twice", round(float(2*np.exp(-0.5)*0.125), 4))
print(" the same scheme leaves untouched the share b_0 + sum b_r theta^r of the particles; exact is exp(-(1-theta) zeta):")
for zeta in [0.5]:
    b0 = 2 * np.exp(-zeta / 2) - 1
    for theta in [0.0, 0.5]:
        unt = b0 + sum(2 * np.exp(-zeta / 2) * (zeta / 2) ** r / factorial(r) * theta ** r for r in range(1, 40))
        print(f"   zeta {zeta}, theta {theta}: scheme {unt:.5f}, exact {np.exp(-(1-theta)*zeta):.5f}  (so it is of the first order only for the whole gas)")
