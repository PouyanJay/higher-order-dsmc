"""What the paper says of the probabilities of a step, checked with whole
numbers and fractions, for the orders 1 to 24.

    python3 probabilities.py

(1) The closed form of the factors obeys their recursion. (2) The shares of
every order add up to one. (3) The share of the group one below the last
is the first to reach nothing, at 2/(m+1): every other share is above
nothing from there down to the step nothing, which is read from its
Bernstein form, whose factors are then all above nothing. (4) The rounds
make N zeta / 2 collisions, whatever the order.
"""

from fractions import Fraction
from math import comb, factorial

HIGHEST = 24


def closed(k, j):
    return (-1) ** k * sum((-1) ** i * comb(j, i) * (i + 1) ** k for i in range(j + 1))


def shares(m):
    """The shares of the order m: for each group its factors by the power
    of the step."""
    return [[Fraction(closed(k, j), factorial(k)) for k in range(m + 1)] for j in range(m + 1)]


def bernstein(factors, end):
    """The factors of a polynomial on 0 to `end` in Bernstein's form: if
    none is under nothing, neither is the polynomial."""
    n = len(factors) - 1
    scaled = [c * end**k for k, c in enumerate(factors)]
    return [sum(Fraction(comb(i, k), comb(n, k)) * scaled[k] for k in range(i + 1)) for i in range(n + 1)]


def at_least_nothing(factors, end, deep=0):
    """Whether a polynomial is at least nothing on 0 to `end`, by halving."""
    form = bernstein(factors, end)
    if min(form) >= 0:
        return True
    if form[0] < 0 or form[-1] < 0 or deep > 20:
        return False
    # On the upper half: put end/2 + x in the place of x.
    half = end / 2
    n = len(factors) - 1
    moved = [sum(factors[k] * comb(k, i) * half ** (k - i) for k in range(i, n + 1)) for i in range(n + 1)]
    return at_least_nothing(factors, half, deep + 1) and at_least_nothing(moved, half, deep + 1)


def main():
    for k in range(HIGHEST):
        for j in range(k + 2):
            assert closed(k + 1, j) == (j * closed(k, j - 1) if j else 0) - (j + 1) * closed(k, j)
    for m in range(1, HIGHEST + 1):
        a = shares(m)
        assert [sum(a[j][k] for j in range(m + 1)) for k in range(m + 1)] == [1] + [0] * m
        longest = Fraction(2, m + 1)
        assert a[m - 1][m - 1 :] == [1, -Fraction(m + 1, 2)] and a[m][m] == 1
        assert all(at_least_nothing(a[j], longest) for j in range(m + 1)), m
        # The pairs of the rounds, as twice their number over N.
        pairs = {}
        for k in range(m, 0, -1):
            pairs[k] = [a[k][p] + sum(pairs[l][p] / l for l in range(k + 1, m + 1)) for p in range(m + 1)]
        assert [sum(pairs[k][p] for k in pairs) for p in range(m + 1)] == [0, 1] + [0] * (m - 1)
    print("the orders 1 to %d: the recursion, the sums, the longest step 2/(m+1) and N zeta / 2 collisions" % HIGHEST)


if __name__ == "__main__":
    main()
