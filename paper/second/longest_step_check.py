"""The longest step: no share is negative up to 2/(m+1), at any order.

Run from paper/:  uv run python second/longest_step_check.py

The proof stands in Appendix A of the paper (the proposition "The longest
step"). This program follows it step by step with whole numbers and exact
fractions, for the orders 1 to HIGHEST, and then tests the statement itself in
a way that does not use the proof.

Every check stops with an error if it fails. Each step has a control beside it,
a version with one thing wrong that must fail.
"""

from fractions import Fraction
from math import comb, factorial

HIGHEST = 40


def check(name, ok, shown):
    print(("ok    " if ok else "FAILS ") + name + ": " + shown)
    if not ok:
        raise SystemExit("a check failed: " + name)


def factors(last):
    """c[k][j] by the rule of the paper: c(k+1, j) = j c(k, j-1) - (j+1) c(k, j), from c(0, 0) = 1."""
    c = [[0] * (last + 2) for _ in range(last + 1)]
    c[0][0] = 1
    for k in range(last):
        for j in range(k + 2):
            c[k + 1][j] = (j * c[k][j - 1] if j else 0) - (j + 1) * c[k][j]
    return c


def ways(top):
    """S[n][r]: the ways to put n things into r blocks, none empty, by counting: the new thing joins a block or makes one."""
    s = [[0] * (top + 2) for _ in range(top + 1)]
    s[0][0] = 1
    for n in range(1, top + 1):
        for r in range(1, n + 1):
            s[n][r] = r * s[n - 1][r] + s[n - 1][r - 1]
    return s


def partitions(n):
    """All the ways to put the things 0..n-1 into blocks, listed one by one."""
    if n == 0:
        yield []
        return
    for rest in partitions(n - 1):
        for i in range(len(rest)):
            yield rest[:i] + [rest[i] + [n - 1]] + rest[i + 1:]
        yield rest + [[n - 1]]


def bernstein(coefficients, end):
    """The Bernstein form of a polynomial on 0 to `end`: if none of its numbers is negative, neither is the polynomial."""
    n = len(coefficients) - 1
    scaled = [c * end**k for k, c in enumerate(coefficients)]
    return [sum(Fraction(comb(i, k), comb(n, k)) * scaled[k] for k in range(i + 1)) for i in range(n + 1)]


def not_negative(coefficients, end, deep=0):
    """Whether a polynomial is at least nothing on the whole of 0 to `end`, by halving."""
    form = bernstein(coefficients, end)
    if min(form) >= 0:
        return True
    if form[0] < 0 or form[-1] < 0 or deep > 24:
        return False
    half = end / 2
    n = len(coefficients) - 1
    moved = [sum(coefficients[k] * comb(k, i) * half ** (k - i) for k in range(i, n + 1)) for i in range(n + 1)]
    return not_negative(coefficients, half, deep + 1) and not_negative(moved, half, deep + 1)


C = factors(HIGHEST + 1)
S = ways(HIGHEST + 3)

# 1. The sign and the size of a factor, from the rule of the paper and from counting.
cases = [(k, j) for k in range(HIGHEST + 2) for j in range(k + 1)]
check("a factor has the sign (-1)^(k-j) and the size j! S(k+1, j+1)",
      all(C[k][j] == (-1) ** (k - j) * factorial(j) * S[k + 1][j + 1] for k, j in cases), "%d factors, k up to %d" % (len(cases), HIGHEST + 1))
check("control: with S(k, j) in the place of S(k+1, j+1) this fails",
      not all(C[k][j] == (-1) ** (k - j) * factorial(j) * S[k][j] for k, j in cases), "told apart")
listed = {(n, r): sum(1 for p in partitions(n) if len(p) == r) for n in range(1, 9) for r in range(1, n + 1)}
check("the rule of S counts the ways, listed one by one", all(S[n][r] == v for (n, r), v in listed.items()), "%d cases, up to 8 things" % len(listed))

# 2. Joining two blocks: S(n, r-1) <= r(r-1)/2 S(n, r) for n >= r >= 1, and so S(n+1, r) <= r(r+1)/2 S(n, r).
pairs = [(n, r) for r in range(1, HIGHEST + 3) for n in range(r, HIGHEST + 3)]
check("S(n, r-1) <= r(r-1)/2 S(n, r) for n >= r >= 1", all(2 * S[n][r - 1] <= r * (r - 1) * S[n][r] for n, r in pairs), "%d cases" % len(pairs))
check("S(n+1, r) <= r(r+1)/2 S(n, r) for n >= r >= 1", all(2 * S[n + 1][r] <= r * (r + 1) * S[n][r] for n, r in pairs if n + 1 <= HIGHEST + 3), "n up to %d" % (HIGHEST + 2))
check("control: no smaller number does, the two sides are equal at n = r",
      all(2 * S[r][r - 1] == r * (r - 1) * S[r][r] for r in range(2, HIGHEST + 3)), "equal for every r from 2")
check("control: for n = r - 1 the bound fails", all(2 * S[r - 1][r - 1] > r * (r - 1) * S[r - 1][r] for r in range(2, HIGHEST + 3)), "fails, as n >= r is needed")
onto = True
for n in range(2, 9):
    every = [sorted(map(tuple, p)) for p in partitions(n)]
    for r in range(2, n + 1):
        joined = set()
        for p in every:
            if len(p) == r:
                for a in range(r):
                    for b in range(a + 1, r):
                        q = [x for i, x in enumerate(p) if i not in (a, b)] + [tuple(sorted(p[a] + p[b]))]
                        joined.add(tuple(sorted(q)))
        onto = onto and joined == {tuple(p) for p in every if len(p) == r - 1}
check("every way into r-1 blocks comes from joining two blocks of a way into r", onto, "listed, up to 8 things")

# 3. The terms of a share do not grow, link by link, at the longest step and at shorter ones.
links = 0
for m in range(1, HIGHEST + 1):
    for part in (0, 1, 5, 9, 10):
        z = Fraction(2, m + 1) * Fraction(part, 10)
        for j in range(m):
            u = [Fraction(abs(C[k][j]), factorial(k)) * z**k for k in range(j, m + 1)]
            for i, k in enumerate(range(j, m)):
                first = Fraction((j + 1) * (j + 2), 2 * (k + 1)) * z * u[i]
                second = Fraction(j + 2, 2) * z * u[i]
                third = Fraction(j + 2, m + 1) * u[i]
                if not (u[i + 1] <= first <= second <= third <= u[i]):
                    raise SystemExit("a link fails: m %d, j %d, k %d, step %s" % (m, j, k, z))
                links += 1
            share = sum(Fraction(C[k][j], factorial(k)) * z**k for k in range(j, m + 1))
            if share != sum((-1) ** i * x for i, x in enumerate(u)) or share < 0:
                raise SystemExit("a share fails: m %d, j %d, step %s" % (m, j, z))
check("u(k+1) <= (j+1)(j+2)/(2(k+1)) z u(k) <= (j+2)/2 z u(k) <= (j+2)/(m+1) u(k) <= u(k)", True, "%d links, orders 1 to %d, five steps up to 2/(m+1)" % (links, HIGHEST))
grows = 0
for m in range(1, HIGHEST + 1):
    z = Fraction(2, m + 1) * Fraction(101, 100)
    j = m - 1
    u = [Fraction(abs(C[k][j]), factorial(k)) * z**k for k in range(j, m + 1)]
    grows += u[1] > u[0] and sum(Fraction(C[k][j], factorial(k)) * z**k for k in range(j, m + 1)) < 0
check("control: one per cent beyond 2/(m+1) the terms of the group m-1 grow and its share is negative", grows == HIGHEST, "%d of %d orders" % (grows, HIGHEST))
u = [Fraction(abs(C[k][1]), factorial(k)) * Fraction(1, 2) ** k for k in range(1, 4)]
check("the example of the proof: order 3, group 1, step 1/2", [round(float(x), 3) for x in u] == [0.5, 0.375, 0.146] and round(float(u[0] - u[1] + u[2]), 3) == 0.271,
      "terms %s, share %.3f" % (", ".join("%.3f" % float(x) for x in u), float(u[0] - u[1] + u[2])))

# 4. The statement itself, on the whole of 0 to 2/(m+1), without the proof.
shares = 0
for m in range(1, HIGHEST + 1):
    for j in range(m + 1):
        if not not_negative([Fraction(C[k][j], factorial(k)) if k >= j else Fraction(0) for k in range(m + 1)], Fraction(2, m + 1)):
            raise SystemExit("a share is negative somewhere: m %d, j %d" % (m, j))
        shares += 1
check("no share is negative anywhere from 0 to 2/(m+1), by its Bernstein form", True, "%d shares, orders 1 to %d" % (shares, HIGHEST))
beyond = sum(not not_negative([Fraction(C[k][m - 1], factorial(k)) if k >= m - 1 else Fraction(0) for k in range(m + 1)], Fraction(2, m + 1) * Fraction(101, 100))
             for m in range(1, HIGHEST + 1))
check("control: on a range one per cent longer the test finds the negative share of the group m-1", beyond == HIGHEST, "%d of %d orders" % (beyond, HIGHEST))
needle = [Fraction(1, 10**6)] + [Fraction(0)] * 0 + [Fraction(-2, 1000), Fraction(1)]            # x^2 - 0.002 x + 1e-6 = (x - 0.001)^2
needle[0] -= Fraction(1, 10**9)                                                                   # dips under nothing near 0.001 only
check("control: the test finds a dip that a grid of 41 points would miss",
      not not_negative(needle, Fraction(1)) and all(sum(c * Fraction(i, 40) ** k for k, c in enumerate(needle)) >= 0 for i in range(41)), "found")

print("all checks passed")
