"""The force between two atoms of argon as quantum mechanics gives it.

The force of Lennard-Jones (kernels.h) has the right shape and not the
right numbers: with the constants in use its gas is as viscous as argon at
about 600 kelvin, 2% more at 300, and 8% less at 8000, which is how hot
argon is behind a shock wave at Mach 9. The energy of two atoms of argon
at a distance was worked out from quantum mechanics, with nothing fitted
to a measured gas, by Jaeger, Hellmann, Bich and Vogel (Molecular Physics
107, 2181, 2009), who give it as

    A exp(a1 R + a2 R^2 + a3 / R + a4 / R^2)
      - sum over n = 3 to 8 of C2n / R^2n (1 - exp(-b R) sum over k = 0
        to 2n of (b R)^k / k!)

in kelvin, with R in nanometres: a wall of one exponential, and the pull
of two clouds of electrons, damped where the clouds overlap. Its well is
143.123 kelvin deep at 0.3762 nm. Vogel and others (Molecular Physics 108,
3335, 2010) hold the gas it makes against the measured ones, and Dias and
Sharipov (2017) have computed the shock wave with it.

The checks (path_checks.py) hold the numbers below against what does not
hang on them: the depth and the place of the well as the paper prints
them, and the viscosity of argon from 100 to 8000 kelvin, as the reference
of Sotiriadou and others (2025) has it.

That expression is far too long for the inner loop of a path. What the
kernels take is a table, made here: the pull of the force over the
distance, as a cubic in the square of the distance in each of `PIECES`
pieces from `NEAREST` diameters to the reach, which joins its neighbours
with its slope. A path then needs no root and no power. The energy that
goes with the table is its integral, in this file alone, for the theory
(path_theory.py).
"""

import math

# Kelvin and nanometres.
A = 4.61330146e7
A1, A2, A3, A4 = -2.98337630e1, -9.71208881, 2.75206827e-2, -1.01489050e-2
B = 4.02517211e1
DISPERSION = {
    6: 4.42812017e-1, 8: 3.26707684e-2, 10: 2.45656537e-3, 12: 1.88246247e-4, 14: 1.47012192e-5, 16: 1.17006343e-6,
}
# The depth of the well and where the force ends: the units of the paths.
DEPTH = 143.12316
DIAMETER = 0.3357410
# The pieces of the table, and how near two atoms come in it, in
# diameters: the energy there is some 2500 depths of the well, which no
# pair of a wave at Mach 9 has.
PIECES = 512
NEAREST = 0.4


def energy_in_kelvin(r):
    """The energy of two atoms at the distance `r`, in nanometres."""
    out = A * math.exp(A1 * r + A2 * r * r + A3 / r + A4 / (r * r))
    x = B * r
    for n, c in DISPERSION.items():
        term = total = 1.0
        for k in range(1, n + 1):
            term *= x / k
            total += term
        out -= c / r**n * (1.0 - math.exp(-x) * total)
    return out


def slope_in_kelvin(r):
    """The change of that energy with the distance."""
    wall = A * math.exp(A1 * r + A2 * r * r + A3 / r + A4 / (r * r))
    out = wall * (A1 + 2.0 * A2 * r - A3 / (r * r) - 2.0 * A4 / (r * r * r))
    x = B * r
    for n, c in DISPERSION.items():
        term = total = 1.0
        for k in range(1, n + 1):
            term *= x / k
            total += term
        damped = 1.0 - math.exp(-x) * total
        out -= c / r**n * (B * math.exp(-x) * term - n / r * damped)
    return out


def pull_at(square):
    """The force over the distance, in depths of the well over the square
    of the diameter, at that square of the distance in diameters. Above
    nothing it pushes."""
    r = math.sqrt(square)
    return -slope_in_kelvin(r * DIAMETER) * DIAMETER / DEPTH / r


class Table:
    """The force of argon out to `reach` diameters, in pieces."""

    name = "the force of quantum mechanics"

    def __init__(self, reach, pieces=PIECES, nearest=NEAREST):
        self.reach = reach
        self.pieces = pieces
        self.first = nearest * nearest
        self.width = width = (reach * reach - self.first) / pieces
        by = 1e-4 * width
        at = [self.first + i * width for i in range(pieces + 1)]
        values = [pull_at(s) for s in at]
        slopes = [(pull_at(s + by) - pull_at(s - by)) / (2.0 * by) * width for s in at]
        self.rows = []
        for a, b, da, db in zip(values, values[1:], slopes, slopes[1:]):
            self.rows.append((a, da, 3.0 * (b - a) - 2.0 * da - db, 2.0 * (a - b) + da + db))
        # The energy at the far end of each piece: that of the table is
        # nothing at the reach, with no jump.
        self.beyond = [0.0] * pieces
        for i in range(pieces - 1, 0, -1):
            a, b, c, d = self.rows[i]
            self.beyond[i - 1] = self.beyond[i] + 0.5 * width * (a + b / 2.0 + c / 3.0 + d / 4.0)

    def energy(self, square):
        """The energy at that square of the distance: what the force of
        the table gives a pair from there to the reach."""
        place = (square - self.first) / self.width
        i = min(max(int(place), 0), self.pieces - 1)
        t = place - i
        a, b, c, d = self.rows[i]
        left = (a + b / 2.0 + c / 3.0 + d / 4.0) - t * (a + t * (b / 2.0 + t * (c / 3.0 + t * d / 4.0)))
        return self.beyond[i] + 0.5 * self.width * left

    def numbers(self):
        """The table as the kernels take it, behind the numbers of the
        gas: how many pieces, where the first begins, one over the width
        of a piece, and the four numbers of each."""
        return [float(self.pieces), self.first, 1.0 / self.width] + [x for row in self.rows for x in row]


_TABLES = {}


def table(reach):
    if reach not in _TABLES:
        _TABLES[reach] = Table(reach)
    return _TABLES[reach]


if __name__ == "__main__":
    t = table(2.5)
    worst = max(
        (abs(t.energy(s * s) / ((energy_in_kelvin(s * DIAMETER) - energy_in_kelvin(2.5 * DIAMETER)) / DEPTH) - 1.0), s)
        for s in [0.41 + 0.001 * i for i in range(560)]
    )
    print("the energy of the table is that of the paper to %.1e of itself, at %.3f diameters the worst" % worst)
    lowest = min((energy_in_kelvin(0.37 + 1e-5 * i), 0.37 + 1e-5 * i) for i in range(1200))
    print("the well: %.3f kelvin at %.5f nm; the energy at the diameter %.1e kelvin" % (-lowest[0], lowest[1], energy_in_kelvin(DIAMETER)))
