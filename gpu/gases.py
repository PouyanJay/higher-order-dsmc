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

import argon_force
import molecule_force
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
    time: the same gas, to what a stride leaves of the angles.

    `force` is another force than that of Lennard-Jones, as a table
    (argon_force.py); its paths are taken in steps of time."""

    kinds = 1
    name = "atoms followed along their path"
    power = 1.0
    softness = 1.0

    def __init__(self, well=WELL_OF_ARGON, reach=REACH, stride=STRIDE, by_way=False, force=None):
        if by_way and force:
            raise ValueError("the paths of a force from a table are taken in steps of time")
        self.well = well
        self.reach = reach
        self.stride = stride
        self.by_way = by_way
        if by_way:
            self.name = "atoms followed along their path by way"
        self.force = force
        second, third = integrals_of_the_gas(well, reach, force=force)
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
        warmer = integrals_of_the_gas(well * math.exp(by), reach, 64, 96, force)[0]
        colder = integrals_of_the_gas(well * math.exp(-by), reach, 64, 96, force)[0]
        self.omega = 0.5 - math.log(warmer / colder) / (2.0 * by)

    def rate(self, speed):
        return self.factor * speed

    def bound(self, hottest=1.0):
        return self.rate(FASTEST * math.sqrt(hottest))

    def numbers(self, hottest=1.0):
        return [
            1.0, self.power, FASTEST * math.sqrt(hottest), self.softness, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, self.well, self.reach, self.stride, 1.0 if self.by_way else 0.0,
        ] + (self.force.numbers() if self.force else [0.0])


def atoms_followed(stride=STRIDE, by_way=False):
    return AtomsFollowed(stride=stride, by_way=by_way)


def atoms_followed_by_way(stride=STRIDE):
    """The same gas with its paths taken in steps of one length of way
    (kernels.h), which a slow pair does not hold a round back by."""
    return AtomsFollowed(stride=stride, by_way=True)


# Argon at 300 kelvin by its own force: the temperature over the depth of
# the well that quantum mechanics gives.
KELVIN = 300.0


def argon(stride=STRIDE, kelvin=KELVIN, reach=REACH):
    """Argon by the force that quantum mechanics gives between two of its
    atoms (argon_force.py), every collision followed along its path."""
    gas = AtomsFollowed(kelvin / argon_force.DEPTH, reach, stride, force=argon_force.table(reach))
    gas.name = "argon by its own force"
    return gas


# Molecules that turn: how far the force between two of them reaches, in
# angstrom, the share of that at which it begins to fade, and the most the
# centres move in one step of a path.
REACH_OF_MOLECULES = 12.0
FADES_FROM = 0.8
STRIDE_OF_MOLECULES = 0.03
# The speeds of sound of a gas of atoms and of one of rods that turn come
# from these: the heat that the gas takes at one pressure over the heat
# that it takes in one volume.
HEAT_RATIO_OF_ATOMS = 5.0 / 3.0
HEAT_RATIO_OF_RODS = 7.0 / 5.0


class MoleculesFollowed:
    """A gas of molecules that turn (kernels.h, molecule_force.py): stiff
    rods, whose every collision is followed along its path, with the two
    rods turning as they pass.

    The gas at rest is at `kelvin`. The force is cut off at `reach`
    angstrom between the centres, and fades to nothing from the share
    `fades_from` of that. `stride` is the most that the centres move in
    one step of a path, in angstrom.

    Two molecules meet when they would pass within the reach of each
    other, as the atoms that are followed do (`AtomsFollowed`). The unit
    of time is taken from the viscosity that the paper of the force
    calculated for it at `kelvin`: it is the one in which hard spheres of
    that viscosity collide once, so a molecule meets another `meetings`
    times in it. With that, the viscosity of the gas at rest is 1.25 in
    these units if the paths give the viscosity of the paper, which is a
    thing to measure and not to take as given. A molecule that has no
    table of its viscosity is given a `diameter` in angstrom in its place.

    The gas has five ways to hold energy, three of its flight and two of
    its turning, so its heats are in the ratio 7 to 5."""

    kinds = 1
    power = 1.0
    softness = 1.0
    by_way = False
    force = None
    turns = True
    heat_ratio = HEAT_RATIO_OF_RODS

    def __init__(
        self, molecule, kelvin=300.0, reach=REACH_OF_MOLECULES, stride=STRIDE_OF_MOLECULES,
        fades_from=FADES_FROM, diameter=None,
    ):
        self.molecule = molecule
        self.name = "%s at %g kelvin, every collision followed" % (molecule.name, kelvin)
        self.kelvin = kelvin
        # The temperature of the gas at rest in the unit of the energies of
        # the force, which is the kelvin.
        self.well = kelvin
        self.reach = reach
        self.stride = stride
        self.fades_from = fades_from * reach
        # Past the table of the paper the unit of time is from the table
        # carried on, and the gas says so by its name: its viscosity is
        # then held against no number of the paper.
        self.past_the_table = diameter is None and not molecule.in_the_table(kelvin)
        if self.past_the_table:
            self.name += ", its unit of time from the table of its viscosity carried on"
        self.diameter = diameter if diameter is not None else molecule.diameter(kelvin, carried_on=True)
        self.meetings = (reach / self.diameter) ** 2
        self.factor = self.meetings * math.gamma(1.5) / (2.0 * math.gamma(2.0))
        # What the viscosity is if the paths give that of the paper.
        self.viscosity = 1.25
        self.time_of_the_stress = self.viscosity
        # For the small corrections of a shear wave alone (flow.py): the
        # heat that the gas conducts by the rule of Eucken, which gives
        # rods a Prandtl number of 14 over 19, and the power of the
        # temperature that the viscosity goes as, from the table of the
        # paper where the molecule has one. A molecule with no table is
        # given the power of air, which is a guess.
        self.prandtl = 4.0 * self.heat_ratio / (9.0 * self.heat_ratio - 5.0)
        self.time_of_the_heat_flux = self.viscosity / self.prandtl
        self.conduction = self.heat_ratio / (self.heat_ratio - 1.0) * self.viscosity / self.prandtl
        self.omega = EXPONENT_OF_AIR
        if molecule.viscosities:
            # Near an end of the table and past it, from the table carried
            # on, as the unit of time is.
            low, high = kelvin / 1.05, kelvin * 1.05
            self.omega = math.log(molecule.viscosity(high, True) / molecule.viscosity(low, True)) / math.log(high / low)

    def rate(self, speed):
        return self.factor * speed

    def bound(self, hottest=1.0):
        return self.rate(FASTEST * math.sqrt(hottest))

    def numbers(self, hottest=1.0):
        return [
            1.0, self.power, FASTEST * math.sqrt(hottest), self.softness, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, self.well, self.reach, self.stride, 0.0,
        ] + self.molecule.numbers(self.reach, self.fades_from)


def nitrogen(kelvin=300.0, **more):
    """Nitrogen by the force that quantum mechanics gives two of its
    molecules (molecule_force.py), every collision followed."""
    return MoleculesFollowed(molecule_force.nitrogen(), kelvin, **more)


def carbon_dioxide(kelvin=300.0, **more):
    """Carbon dioxide by the force that quantum mechanics gives two of its
    molecules (molecule_force.py), every collision followed."""
    return MoleculesFollowed(molecule_force.carbon_dioxide(), kelvin, **more)


def made_up_rotors(kelvin=300.0, **more):
    """A gas of the made-up rotor of molecule_force.py: for checking the
    machinery, and no gas of nature."""
    more.setdefault("diameter", molecule_force.DIAMETER_OF_THE_MADE_UP_ROTOR)
    return MoleculesFollowed(molecule_force.a_made_up_rotor(), kelvin, **more)


GASES = {
    "maxwell": maxwell_molecules,
    "hard": hard_spheres,
    "vhs": variable_hard_spheres,
    "vss": variable_soft_spheres,
    "soft-maxwell": soft_maxwell_molecules,
    "followed": atoms_followed,
    "followed-by-way": atoms_followed_by_way,
    "argon": argon,
    "nitrogen": nitrogen,
    "carbon-dioxide": carbon_dioxide,
    "made-up-rotors": made_up_rotors,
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
