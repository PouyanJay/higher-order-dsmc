"""What the theory says of a gas whose collisions are followed along their
path: atoms that pull and push each other by the force of Lennard-Jones,
cut off at a reach and raised to end at nothing there (kernels.h), or by
the force of a table (argon_force.py), where one is given.

Nothing here follows a path. The angle by which a pair is turned is taken
from the integral that gives it for a force that depends on the distance
alone, which is another way to the same number: the checks hold the paths
of the kernels against it. From the angles come the two integrals that the
viscosity and the heat conduction of a gas are made of in the theory of
Chapman and Enskog.

Lengths are in diameters of the atom, energies in depths of the well.
"""

import math
from functools import lru_cache


@lru_cache(maxsize=None)
def points_of_gauss(n):
    """The points and the weights of Gauss's rule of `n` points, on 0 to
    1."""
    out = []
    for i in range(n):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            slope = n * (x * p1 - p0) / (x * x - 1.0)
            step = p1 / slope
            x -= step
            if abs(step) < 1e-15:
                break
        out.append((0.5 * (x + 1.0), 1.0 / ((1.0 - x * x) * slope * slope)))
    return tuple(out)


def angle_of_a_pair(impact, energy, reach, points=64, looks=400, force=None):
    """The angle by which a pair is turned, from the integral: above
    nothing where the push wins, below where the pull does, and below
    minus pi where the two circle each other before they part.

    With u for one over the distance, the angle that the line between the
    two sweeps from the reach in to where they are nearest is the integral
    of impact / sqrt(1 - impact^2 u^2 - energy_of_the_force(u) / energy).
    Its end is where the root is nothing, and is taken out by going along
    the square root of what is left of the way."""
    if impact >= reach:
        return 0.0
    shift = 4.0 * (reach**-12 - reach**-6)
    of_the_force = force.energy if force else None

    def left(u):
        if of_the_force:
            return 1.0 - impact * impact * u * u - of_the_force(1.0 / (u * u)) / energy
        u6 = u**6
        return 1.0 - impact * impact * u * u - (4.0 * (u6 * u6 - u6) - shift) / energy

    start = 1.0 / reach
    # Where the two are nearest: the first place from the reach inwards at
    # which nothing is left of the motion along the line between them.
    least = 2.45 if force else 2.0
    far = max(least, 1.0 / impact if impact > 0.0 else least)
    low, high = start, None
    for i in range(1, looks + 1):
        u = start + (far - start) * i / looks
        if left(u) <= 0.0:
            high = u
            break
        low = u
    if high is None:
        raise ValueError("a pair that never turns back: its energy is out of range")
    for _ in range(60):
        middle = 0.5 * (low + high)
        if left(middle) > 0.0:
            low = middle
        else:
            high = middle
    nearest = low
    span = nearest - start
    swept = 0.0
    for t, weight in points_of_gauss(points):
        still = left(nearest - span * t * t)
        if still <= 0.0:
            # A pair that all but circles is turned back by a thin wall
            # farther out, which the looks stepped over: look closer.
            if looks > 200000:
                raise ValueError("no place found at which this pair turns back")
            return angle_of_a_pair(impact, energy, reach, points, 8 * looks, force)
        swept += weight * 2.0 * span * t * impact / math.sqrt(still)
    return math.pi - 2.0 * (math.asin(impact / reach) + swept)


def share_turned(energy, reach, of, across=96, force=None):
    """The mean of `of(angle)` over the pairs of one energy that meet:
    every place in the circle of the reach is as likely."""
    total = 0.0
    for beta, weight in points_of_gauss(across):
        total += weight * 2.0 * beta * of(angle_of_a_pair(beta * reach, energy, reach, force=force))
    return total


@lru_cache(maxsize=None)
def integrals_of_the_gas(well, reach, speeds=128, across=192, force=None):
    """The two integrals of the theory for a gas at the temperature `well`
    depths of the well: of exp(-g^2) g^7 and of exp(-g^2) g^9 times the
    mean of the square of the sine of the angle, over the speeds g of a
    pair in units of its thermal speed. Hard spheres give 2 and 8."""
    second = third = 0.0
    top = 6.0
    for point, weight in points_of_gauss(speeds):
        g = top * point
        mean = share_turned(well * g * g, reach, lambda angle: math.sin(angle) ** 2, across, force)
        common = top * weight * math.exp(-g * g) * g**7 * mean
        second += common
        third += common * g * g
    return second, third


def collision_integral(well, reach, force=None):
    """The collision integral of the viscosity as the tables give it:
    over that of hard spheres of the diameter of the atom."""
    return 0.5 * reach * reach * integrals_of_the_gas(well, reach, 64, 96, force)[0]
