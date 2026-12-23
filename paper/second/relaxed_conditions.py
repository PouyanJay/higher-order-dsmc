"""Do the shares of H-DSMC meet the conditions of the time relaxed methods?

    uv run python second/relaxed_conditions.py

Section 12.1 of the second version of the paper says that they meet two of the three and not the
third. This checks it with exact fractions, for the orders 1 to 8.

The time relaxed methods write a step as a sum of the terms of Wild's sum and
of the gas in equilibrium, with weights A_0 .. A_m and A_(m+1) that are not
negative for a step of any length (Pareschi and Russo 2001). The weights are
left open under three conditions:

  1. for a short step they are right to the first order: A_1 / tau -> 1 and
     A_k / tau -> 0 for k >= 2, where tau = 1 - exp(-zeta) = zeta + ...;
  2. they add up to one;
  3. for a long step all of them vanish but that of equilibrium.

The shares of H-DSMC are those of Equation (16) of the paper (its label is eq:step),

    a_j(zeta) = sum_{k=j..m} c_kj zeta^k / k!,
    c_(k+1,j) = j c_(k,j-1) - (j+1) c_kj,   c_00 = 1,

and nothing is given to equilibrium. So the third condition cannot hold: the
shares of the groups add up to one by themselves. What is left to check is the
first condition, the second, and where the shares stop being nonnegative.

The script fails if a check does not come out as the paper says.
"""

from fractions import Fraction
from math import factorial

ORDERS = range(1, 9)
POINTS = 400          # steps between 0 and the longest one at which the signs are looked at
PAST = Fraction(101, 100)   # and one step just past the longest


def factors(top):
    """c[k][j] of the recursion, for k and j up to top."""
    c = [[Fraction(0)] * (top + 2) for _ in range(top + 2)]
    c[0][0] = Fraction(1)
    for k in range(top + 1):
        for j in range(top + 1):
            below = c[k][j - 1] if j else Fraction(0)
            c[k + 1][j] = j * below - (j + 1) * c[k][j]
    return c


def shares(order, c):
    """The share of each group as the list of its coefficients of zeta^0 .. zeta^order."""
    return [[c[k][j] / factorial(k) if k >= j else Fraction(0) for k in range(order + 1)]
            for j in range(order + 1)]


def value(polynomial, zeta):
    return sum(a * zeta ** k for k, a in enumerate(polynomial))


def main():
    c = factors(max(ORDERS) + 1)
    print("order  short step  sum is one  nonnegative up to 2/(m+1)  least share just past it")
    for order in ORDERS:
        a = shares(order, c)

        # 1. The share of the group 1 begins with zeta, and no later share has a
        #    term below zeta^2.
        short = a[1][0] == 0 and a[1][1] == 1 and all(
            a[j][0] == 0 and a[j][1] == 0 for j in range(2, order + 1))

        # 2. The shares add up to one, as polynomials.
        total = [sum(a[j][k] for j in range(order + 1)) for k in range(order + 1)]
        one = total == [Fraction(1)] + [Fraction(0)] * order

        # Nonnegative up to the longest step, and not just past it.
        longest = Fraction(2, order + 1)
        inside = all(value(a[j], longest * Fraction(i, POINTS)) >= 0
                     for j in range(order + 1) for i in range(POINTS + 1))
        past = min(value(a[j], longest * PAST) for j in range(order + 1))

        print(f"{order:5d}  {str(short):10s}  {str(one):10s}  {str(inside):25s}  {float(past):+.2e}")
        assert short, f"order {order}: the first condition does not hold"
        assert one, f"order {order}: the shares do not add up to one"
        assert inside, f"order {order}: a share is negative before the longest step"
        assert past < 0, f"order {order}: no share is negative past the longest step"
    print("The first and the second condition hold. The third cannot: nothing is given to equilibrium.")


if __name__ == "__main__":
    main()
