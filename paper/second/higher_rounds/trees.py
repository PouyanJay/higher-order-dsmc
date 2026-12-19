"""Rooted trees and the order conditions of a Runge-Kutta method.

most=None: every tree (a general right hand side).
most=2: no vertex with more than two children (a right hand side that is
quadratic: its third derivative is zero, so the other trees give nothing).
"""
import numpy as np


def trees(order, most=None):
    by = {1: [()]}
    for n in range(2, order + 1):
        found = set()

        def go(left, kids):
            if left == 0:
                found.add(tuple(sorted(kids)))
                return
            if most is not None and len(kids) == most:
                return
            for size in range(1, left + 1):
                for t in by[size]:
                    go(left - size, kids + [t])

        go(n - 1, [])
        by[n] = sorted(found)
    return by


def size(t):
    return 1 + sum(size(k) for k in t)


def density(t):
    out = size(t)
    for k in t:
        out *= density(k)
    return out


def stage(t, A):
    out = np.ones(A.shape[0], dtype=A.dtype)
    for k in t:
        out = out * (A @ stage(k, A))
    return out


def residuals(A, b, order, most=None):
    by = trees(order, most)
    return np.array([b @ stage(t, A) - 1.0 / density(t) for n in range(1, order + 1) for t in by[n]])


if __name__ == "__main__":
    for most in (None, 2):
        by = trees(7, most)
        print("most", most, [len(by[n]) for n in range(1, 8)])
