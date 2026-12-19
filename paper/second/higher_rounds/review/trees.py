"""Rooted trees, densities, symmetries, elementary weights and differentials.

Written from the definitions only (Butcher). A tree is a sorted tuple of its
children, a leaf is ().
"""
from functools import lru_cache
from math import factorial

import numpy as np


def canon(t):
    return tuple(sorted(canon(c) for c in t))


@lru_cache(None)
def trees(n):
    """All rooted unordered trees with n vertices."""
    if n == 1:
        return ((),)
    out = set()

    def parts(total, largest):
        if total == 0:
            yield ()
            return
        for k in range(min(total, largest), 0, -1):
            for rest in parts(total - k, k):
                yield (k,) + rest

    def build(part, idx, current):
        if idx == len(part):
            out.add(tuple(sorted(current)))
            return
        for t in trees(part[idx]):
            build(part, idx + 1, current + [t])

    for part in parts(n - 1, n - 1):
        build(part, 0, [])
    return tuple(sorted(out))


def size(t):
    return 1 + sum(size(c) for c in t)


def gamma(t):
    g = size(t)
    for c in t:
        g *= gamma(c)
    return g


def sigma(t):
    s = 1
    for c in set(t):
        m = t.count(c)
        s *= factorial(m) * sigma(c) ** m
    return s


def maxdeg(t):
    return max([len(t)] + [maxdeg(c) for c in t])


def phivec(t, A):
    """Stage vector: product over children of A @ phivec(child)."""
    v = np.ones(A.shape[0], dtype=A.dtype)
    for c in t:
        v = v * (A @ phivec(c, A))
    return v


def phi(t, A, b):
    return b @ phivec(t, A)


LEAF = ()
T1 = canon(((LEAF, LEAF), (LEAF, LEAF)))
T2 = canon(((LEAF, LEAF), ((LEAF,),)))
T3 = canon((((LEAF,),), ((LEAF,),)))


class Field:
    """F(y) = T(y,y) - y + C(y,y,y), with T and C made symmetric."""

    def __init__(self, T, C=None):
        self.T = 0.5 * (T + T.transpose(0, 2, 1))
        if C is not None:
            Cs = 0
            for p in ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)):
                Cs = Cs + C.transpose((0,) + p)
            C = Cs / 6.0
        self.C = C
        self.n = T.shape[0]

    def t2(self, u, v):
        return np.einsum("kab,a,b->k", self.T, u, v)

    def c3(self, u, v, w):
        return np.einsum("kabc,a,b,c->k", self.C, u, v, w)

    def deriv(self, y, vs):
        m = len(vs)
        if m == 0:
            r = self.t2(y, y) - y
            if self.C is not None:
                r = r + self.c3(y, y, y)
        elif m == 1:
            r = 2 * self.t2(vs[0], y) - vs[0]
            if self.C is not None:
                r = r + 3 * self.c3(vs[0], y, y)
        elif m == 2:
            r = 2 * self.t2(vs[0], vs[1])
            if self.C is not None:
                r = r + 6 * self.c3(vs[0], vs[1], y)
        elif m == 3 and self.C is not None:
            r = 6 * self.c3(vs[0], vs[1], vs[2])
        else:
            r = np.zeros(self.n)
        return r

    def eldiff(self, t, y):
        return self.deriv(y, [self.eldiff(c, y) for c in t])

    # truncated power series in h: array (deg+1, n)
    def series(self, Y):
        deg = Y.shape[0] - 1
        out = -Y.copy()
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                out[i + j] += self.t2(Y[i], Y[j])
                if self.C is not None:
                    for k in range(deg + 1 - i - j):
                        out[i + j + k] += self.c3(Y[i], Y[j], Y[k])
        return out


def rk_series(A, b, y0, field, deg):
    """Taylor coefficients in h of one Runge-Kutta step from y0."""
    s = len(b)
    n = len(y0)
    Ks = []
    for i in range(s):
        Y = np.zeros((deg + 1, n))
        Y[0] = y0
        for j in range(i):
            Y[1:] += A[i, j] * Ks[j][:-1]
        Ks.append(field.series(Y))
    Y = np.zeros((deg + 1, n))
    Y[0] = y0
    for j in range(s):
        Y[1:] += b[j] * Ks[j][:-1]
    return Y


def exact_series(y0, field, deg):
    n = len(y0)
    Y = np.zeros((deg + 1, n))
    Y[0] = y0
    for k in range(deg):
        Fk = field.series(Y)[k]
        Y[k + 1] = Fk / (k + 1)
    return Y
