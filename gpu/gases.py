"""The gases of the flows, and what the theory says of each.

The units are the solver's (crates/tests/src/flow.rs): the temperature and
the number density are one where the gas is at rest, and a molecule of
every gas collides once in a unit of time there. So the mean free path is
the same for all of them, the square root of 8 / pi.

A pair collides at a rate that goes as a power of its relative speed,
`factor * speed ** power`: the power 0 is Maxwell molecules, 1 hard
spheres, and 2 - 2 omega the variable hard spheres whose viscosity goes as
the temperature to the power omega. The pairs of a step are counted for
the rate at a relative speed of FASTEST thermal speeds of the hottest gas
of the flow, which is the bound, and the time step is the collision
fraction of the flow over that bound.

The variable soft spheres collide at the rate of the variable hard
spheres and are turned otherwise: the cosine of the angle by which the
relative velocity turns is 2 u^(1/softness) - 1 for u drawn evenly, so a
softness above one makes the small angles come more often. The solver and
the article do not have them. Their viscosity is that of the hard spheres
of the same rate times (softness + 1)(softness + 2) / (6 softness), which
is exact for Maxwell molecules and the first term of the theory for the
others; the terms after it are taken to be what they are for the variable
hard spheres, which is not known to be so.
"""

import math

from path_theory import integrals_of_the_gas

FASTEST = 8.0
MEAN_FREE_PATH = math.sqrt(8.0 / math.pi)
EXPONENT_OF_AIR = 0.77
# Argon as variable soft spheres: Bird's table.
EXPONENT_OF_ARGON = 0.81
SOFTNESS_OF_ARGON = 1.40


def _series_between(of_hard_spheres, a, b, omega):
    """What the terms after the first add to a coefficient: known for hard
    spheres and nothing for Maxwell molecules, and between the two by the
    solver's fit (flow.rs)."""
    s = 2.0 * omega - 1.0
    return 1.0 + (of_hard_spheres - 1.0) * a * (1.0 - s) ** 2 / (a - b * s)


class Gas:
    """One gas of one kind of molecule."""

    kinds = 1

    def __init__(self, name, omega, softness=1.0):
        self.name = name
        self.omega = omega
        self.softness = softness
        self.power = 2.0 - 2.0 * omega
        p = self.power
        # The mean of the rate over the pairs of a gas at rest is one.
        self.factor = math.gamma(1.5) / (2.0**p * math.gamma(0.5 * (p + 3.0)))
        first = 1.875 * math.sqrt(math.pi) * 4.0 ** (omega - 0.5) / (math.gamma(4.5 - omega) * self.factor)
        soft = (softness + 1.0) * (softness + 2.0) / (6.0 * softness)
        self.viscosity = _series_between(1.016034, 202.0, 6.0, omega) * first * soft
        self.conduction = _series_between(1.025218, 44.0, 2.0, omega) * 3.75 * first * soft
        self.time_of_the_stress = self.viscosity
        self.time_of_the_heat_flux = self.conduction / 2.5
        self.prandtl = 2.5 * self.viscosity / self.conduction

    def rate(self, speed):
        return self.factor * speed**self.power

    def bound(self, hottest=1.0):
        """The rate that the pairs of a step are counted for."""
        return self.rate(FASTEST * math.sqrt(hottest))

    def numbers(self, hottest=1.0):
        """The gas as the kernels are given it (kernels.h); the first of
        them is the cost of a collision, which the backend puts in."""
        return [1.0, self.power, FASTEST * math.sqrt(hottest), self.softness, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]


def maxwell_molecules():
    return Gas("Maxwell molecules", 1.0)


def hard_spheres():
    return Gas("hard spheres", 0.5)


def variable_hard_spheres(omega=EXPONENT_OF_AIR):
    return Gas("variable hard spheres", omega)


def variable_soft_spheres(omega=EXPONENT_OF_ARGON, softness=SOFTNESS_OF_ARGON):
    return Gas("variable soft spheres", omega, softness)


def soft_maxwell_molecules(softness=SOFTNESS_OF_ARGON):
    """Maxwell molecules turned as the variable soft spheres are: the one
    gas of soft spheres whose viscosity the theory gives exactly."""
    return Gas("soft Maxwell molecules", 1.0, softness)


# Argon at about 300 kelvin: the temperature over the depth of the well of
# the force between two of its atoms, which is 119.8 kelvin.
WELL_OF_ARGON = 2.5
# Where the codes that follow molecules cut the force off, in diameters of
# the atom.
REACH = 2.5
# The most an atom moves in one step of its path, in diameters: at this
# the viscosity of the paths is that of the theory to two parts in a
# hundred thousand (path_checks.py).
STRIDE = 0.01


class AtomsFollowed:
    """A gas whose collisions are followed along their path (kernels.h):
    atoms that pull and push each other by the force of Lennard-Jones,
    cut off at `reach` diameters and raised to end at nothing there, at a
    temperature of `well` depths of the well where the gas is at rest.

    Two atoms meet when they would pass within the reach of each other,
    so they are counted as hard spheres of that diameter are, at a rate
    that goes as their relative speed; most of those that meet only graze,
    and are hardly turned. The unit of time of the other gases, in which a
    molecule collides once, would then hang on where the force is cut off
    and not on the gas. So the unit of time is the one in which the
    viscosity is, to the first term of the theory, that of hard spheres
    that collide once in it: an atom meets another `meetings` times in it.

    The viscosity and the heat conduction are the first term of the
    theory of Chapman and Enskog with the second as Kihara gives it, from
    the two integrals of path_theory.py; for hard spheres that is within
    a part in a thousand of all the terms. `omega` is the power of the
    temperature that the viscosity goes as, near the gas at rest.

    `by_way` takes the paths in steps of one length of way and not of
    time: the same gas, to what a stride leaves of the angles."""

    kinds = 1
    name = "atoms followed along their path"
    power = 1.0
    softness = 1.0

    def __init__(self, well=WELL_OF_ARGON, reach=REACH, stride=STRIDE, by_way=False):
        self.well = well
        self.reach = reach
        self.stride = stride
        self.by_way = by_way
        if by_way:
            self.name = "atoms followed along their path by way"
        second, third = integrals_of_the_gas(well, reach)
        self.meetings = 2.0 / second
        self.factor = self.meetings * math.gamma(1.5) / (2.0 * math.gamma(2.0))
        ratio = third / (4.0 * second)
        first = 1.25
        self.viscosity = first * (1.0 + 3.0 / 196.0 * (8.0 * ratio - 7.0) ** 2)
        self.conduction = 3.75 * first * (1.0 + (8.0 * ratio - 7.0) ** 2 / 42.0)
        self.time_of_the_stress = self.viscosity
        self.time_of_the_heat_flux = self.conduction / 2.5
        self.prandtl = 2.5 * self.viscosity / self.conduction
        by = 0.05
        warmer = integrals_of_the_gas(well * math.exp(by), reach, 64, 96)[0]
        colder = integrals_of_the_gas(well * math.exp(-by), reach, 64, 96)[0]
        self.omega = 0.5 - math.log(warmer / colder) / (2.0 * by)

    def rate(self, speed):
        return self.factor * speed

    def bound(self, hottest=1.0):
        return self.rate(FASTEST * math.sqrt(hottest))

    def numbers(self, hottest=1.0):
        return [
            1.0, self.power, FASTEST * math.sqrt(hottest), self.softness, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, self.well, self.reach, self.stride, 1.0 if self.by_way else 0.0,
        ]


def atoms_followed(stride=STRIDE, by_way=False):
    return AtomsFollowed(stride=stride, by_way=by_way)


def atoms_followed_by_way(stride=STRIDE):
    """The same gas with its paths taken in steps of one length of way
    (kernels.h), which a slow pair does not hold a round back by."""
    return AtomsFollowed(stride=stride, by_way=True)


GASES = {
    "maxwell": maxwell_molecules,
    "hard": hard_spheres,
    "vhs": variable_hard_spheres,
    "vss": variable_soft_spheres,
    "soft-maxwell": soft_maxwell_molecules,
    "followed": atoms_followed,
    "followed-by-way": atoms_followed_by_way,
}


class ArgonAndHelium:
    """The mixture of the solver (crates/tests/src/mixture.rs): Maxwell
    molecules of two masses, argon the first kind and helium the second.
    The masses are over their mean; the rates of the three kinds of pair
    are in the ratios of the real gases and have the mean one over the
    pairs of a gas of equal parts.

    The pairs of a step are counted for the largest of the three rates,
    that of argon with helium, and a pair of two like atoms passes the
    test with the chance of its own rate over that. The solver counts
    them otherwise, each kind of pair for a rate of its own; the gas that
    is left obeys the same equation."""

    kinds = 2
    name = "argon and helium"
    power = 0.0
    softness = 1.0
    ATOMIC_MASSES = (39.948, 4.0026)
    DIAMETERS = (4.17, 2.33)
    EXPONENTS = (0.81, 0.66)

    def __init__(self):
        mean = 0.5 * sum(self.ATOMIC_MASSES)
        self.masses = [m / mean for m in self.ATOMIC_MASSES]

        def of(a, b):
            diameter = 0.5 * (self.DIAMETERS[a] + self.DIAMETERS[b])
            exponent = 0.5 * (self.EXPONENTS[a] + self.EXPONENTS[b])
            reduced = self.ATOMIC_MASSES[a] * self.ATOMIC_MASSES[b] / (self.ATOMIC_MASSES[a] + self.ATOMIC_MASSES[b])
            return diameter**2 * (200.0 / 273.0) ** (1.0 - exponent) / math.sqrt(reduced)

        raw = [of(0, 0), of(0, 1), of(1, 1)]
        scale = 4.0 / (raw[0] + 2.0 * raw[1] + raw[2])
        self.rates = [r * scale for r in raw]
        self.factor = max(self.rates)
        m1, m2 = self.masses
        self.diffusion = (m1 + m2) / (m1 * m2 * self.rates[1])

    def bound(self, hottest=1.0):
        return self.factor

    def numbers(self, hottest=1.0):
        return [1.0, 0.0, 1.0, 1.0, 2.0] + self.masses + [r / self.factor for r in self.rates]

    def rate_of_the_drift(self, of_argon=0.5):
        """The rate at which a drift of the two gases through each other
        dies, in a gas of the number density one with that share of
        argon."""
        m1, m2 = self.masses
        return self.rates[1] * (of_argon * m1 + (1.0 - of_argon) * m2) / (m1 + m2)

    def levelled_rate(self, of_argon=0.5):
        """The rate that the solver's H-DSMC counts the pairs of a step
        for (crates/hdsmc/src/mixture.rs): the largest, over the kinds, of
        the rate at which an atom of the kind collides."""
        k = self.rates
        return max(of_argon * k[0] + (1.0 - of_argon) * k[1], of_argon * k[1] + (1.0 - of_argon) * k[2])
