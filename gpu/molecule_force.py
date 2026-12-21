"""The force between two molecules that turn: nitrogen, and carbon dioxide.

A molecule here is a stiff rod: its atoms keep their distances, so it has a
place, a direction and a turning, and no shaking. The force between two of
them is the one that quantum mechanics gives, as Hellmann fitted it:

  nitrogen        R. Hellmann, Mol. Phys. 111 (2013) 387,
                  doi:10.1080/00268976.2012.726379
  carbon dioxide  R. Hellmann, Chem. Phys. Lett. 613 (2014) 133,
                  doi:10.1016/j.cplett.2014.08.057

Both papers give the force the same shape. A molecule has a few sites on
its axis, five for nitrogen and seven for carbon dioxide. Every site of the
one acts on every site of the other, and the energy of the two molecules is
the sum over those pairs of sites. For two sites at the distance R it is

    A exp(-alpha R) - f6(b R) C6 / R^6 - f8(b R) C8 / R^8 + q q' / R,

where f_n(x) = 1 - exp(-x) (1 + x + ... + x^n / n!) takes the pull of the
far field away where the two are near. Nitrogen has no term in R^-8. The
energies are in kelvin and the lengths in angstrom.

The papers print the shape and the deepest place of the well; the numbers
A, alpha, b, C6, C8, the charges and the places of the sites are in the
supplement of each paper. Those of both are in this file, from their
supplements, with the viscosity that each paper calculated for its force.
`a_made_up_rotor()` has every kind of term with numbers that were made up:
it is for checking the machinery, and it is no gas of nature.

`Molecule.energy` is the sum written out in Python, with nothing of the
kernels in it, for checking them (molecule_checks.py).
"""

import math

# The charge of the electron squared over 4 pi epsilon_0 and over the
# constant of Boltzmann, in kelvin times angstrom (CODATA 2018).
CHARGE, EPSILON_0, BOLTZMANN = 1.602176634e-19, 8.8541878128e-12, 1.380649e-23
COULOMB = CHARGE * CHARGE / (4.0 * math.pi * EPSILON_0 * BOLTZMANN) * 1e10
# The unit of atomic mass, in kilograms.
ATOMIC_MASS = 1.66053906660e-27
# The most sites the kernels have room for (kernels.h).
MOST_SITES = 8
# How many numbers the kernels are given for a pair of kinds of site.
OF_A_PAIR = 6


class NotInYet(Exception):
    """The constants of a force are not typed in yet."""


def damping(x, n):
    """f_n(x): one, less exp(-x) times the terms of its series up to x^n / n!."""
    term, total = 1.0, 1.0
    for k in range(1, n + 1):
        term *= x / k
        total += term
    return 1.0 - math.exp(-x) * total


class Molecule:
    """A stiff rod with sites on its axis.

    `atoms` are (mass in atomic units, place on the axis in angstrom): they
    give the mass and how hard the rod is to turn. `sites` are (place on the
    axis, kind). `charges` gives each kind its charge, in charges of the
    electron, and `coulomb` is what the product of two charges is
    multiplied by to give kelvin times angstrom: a supplement that gives
    its charges in the root of kelvin times angstrom has it at one.
    `pairs` gives each pair of kinds its (A, alpha, b, C6, C8), in
    kelvin and angstrom. `depth` is the depth of the deepest well of two
    molecules, in kelvin, which the step of a path is taken from. `well` is
    the deepest place as its paper prints it: (distance, first angle, second
    angle, angle between the two planes, depth). `viscosities` is the
    viscosity that its paper calculated, in micropascal seconds by kelvin.
    """

    def __init__(
        self, name, atoms, sites, charges, pairs, depth, well=None, viscosities=None, made_up=False, coulomb=COULOMB,
    ):
        if len(sites) > MOST_SITES:
            raise ValueError("the kernels have room for %d sites" % MOST_SITES)
        self.name = name
        self.atoms = list(atoms)
        self.sites = list(sites)
        self.kinds = sorted({kind for _, kind in sites})
        self.charges = dict(charges)
        self.coulomb = coulomb
        self.pairs = {tuple(sorted(key)): tuple(value) for key, value in pairs.items()}
        self.depth = depth
        self.well = well
        self.viscosities = dict(viscosities or {})
        self.made_up = made_up
        self.mass = sum(m for m, _ in atoms)
        centre = sum(m * z for m, z in atoms) / self.mass
        if abs(centre) > 1e-12:
            raise ValueError("the places on the axis are counted from the centre of mass")
        # How hard the rod is to turn about its centre, in atomic units of
        # mass times angstrom squared, and the same over the reduced mass
        # of two such molecules, which the kernels count the masses in.
        self.inertia = sum(m * z * z for m, z in atoms)
        self.inertia_over_the_reduced_mass = self.inertia / (0.5 * self.mass)
        largest = max(abs(q) for q in self.charges.values())
        if abs(sum(self.charges[kind] for _, kind in sites)) > 1e-9 * max(1.0, largest):
            raise ValueError("the charges of a molecule add up to nothing")

    def row(self, one, other):
        """What the kernels are given for two kinds of site: A, alpha, b,
        C6, C8, and the product of the two charges in kelvin angstrom."""
        a, alpha, b, c6, c8 = self.pairs.get(tuple(sorted((one, other))), (0.0, 0.0, 0.0, 0.0, 0.0))
        return [a, alpha, b, c6, c8, self.coulomb * self.charges[one] * self.charges[other]]

    def numbers(self, reach, fades_from):
        """The molecule as the kernels are given it (kernels.h), for a force
        that fades to nothing between the distance `fades_from` of the two
        centres and `reach`."""
        if not 0.0 < fades_from < reach:
            raise ValueError("the force fades between two distances, the nearer first")
        count = len(self.kinds)
        out = [
            -float(len(self.sites)), float(count), self.inertia_over_the_reduced_mass, self.depth,
            fades_from**2, 1.0 / (reach**2 - fades_from**2),
        ]
        out += [z for z, _ in self.sites]
        out += [float(self.kinds.index(kind)) for _, kind in self.sites]
        for one in self.kinds:
            for other in self.kinds:
                out += self.row(one, other)
        return out

    def of_two_sites(self, one, other, distance):
        a, alpha, b, c6, c8, charges = self.row(one, other)
        energy = a * math.exp(-alpha * distance) + charges / distance
        if c6:
            energy -= damping(b * distance, 6) * c6 / distance**6
        if c8:
            energy -= damping(b * distance, 8) * c8 / distance**8
        return energy

    def energy(self, r, a, b):
        """The energy of two molecules in kelvin, with no fading: `r` is the
        centre of the first as the second sees it, and `a` and `b` are the
        directions of their axes."""
        total = []
        for z, one in self.sites:
            for y, other in self.sites:
                between = [r[k] + z * a[k] - y * b[k] for k in range(3)]
                total.append(self.of_two_sites(one, other, math.sqrt(sum(c * c for c in between))))
        return math.fsum(total)

    def energy_at(self, distance, first, second, between):
        """The same by the distance of the centres, the angle of each axis
        with the line between them, and the angle between the two planes
        that the axes make with that line, in degrees."""
        t1, t2, phi = (math.radians(x) for x in (first, second, between))
        a = (math.sin(t1), 0.0, math.cos(t1))
        b = (math.sin(t2) * math.cos(phi), math.sin(t2) * math.sin(phi), math.cos(t2))
        return self.energy((0.0, 0.0, distance), a, b)

    def faded(self, r, a, b, reach, fades_from):
        """The energy as the kernels have it: faded to nothing at `reach`."""
        square = sum(c * c for c in r)
        if square >= reach * reach:
            return 0.0
        u = (square - fades_from**2) / (reach**2 - fades_from**2)
        left = 1.0 - u**3 * (10.0 - u * (15.0 - 6.0 * u)) if u > 0.0 else 1.0
        return left * self.energy(r, a, b)

    def deepest(self, start=None):
        """The deepest place of the well, looked for from `start` (or from
        the printed one): each of the four numbers in turn, in steps that
        are halved when none of them helps. Gives the four and the depth."""
        at = list(start or self.well[:4])
        steps = [0.1, 5.0, 5.0, 5.0]
        best = self.energy_at(*at)
        for _ in range(200):
            moved = False
            for k in range(4):
                for sign in (1.0, -1.0):
                    there = list(at)
                    there[k] += sign * steps[k]
                    if there[0] <= 0.5:
                        continue
                    value = self.energy_at(*there)
                    if value < best:
                        at, best, moved = there, value, True
            if not moved:
                steps = [0.5 * s for s in steps]
                if steps[0] < 1e-7:
                    break
        return at, -best

    def in_the_table(self, kelvin):
        known = sorted(self.viscosities)
        return bool(known) and known[0] <= kelvin <= known[-1]

    def viscosity(self, kelvin, carried_on=False):
        """The viscosity that the paper of the force calculated, in pascal
        seconds: read from its table, on a straight line between two of its
        temperatures in the logarithms of both. Past the ends of the table
        it is given only if `carried_on` asks for it: the line through the
        last two temperatures of that end, which is no number of the
        paper."""
        if not self.viscosities:
            raise NotInYet("the table of the viscosity of %s is not typed in yet" % self.name)
        known = sorted(self.viscosities)
        if not self.in_the_table(kelvin) and not carried_on:
            raise ValueError("the table of %s runs from %g to %g kelvin" % (self.name, known[0], known[-1]))
        if kelvin in self.viscosities:
            return 1e-6 * self.viscosities[kelvin]
        if kelvin < known[0]:
            above = known[1]
        elif kelvin > known[-1]:
            above = known[-1]
        else:
            above = next(k for k in known if k > kelvin)
        below = known[known.index(above) - 1]
        share = math.log(kelvin / below) / math.log(above / below)
        low, high = math.log(self.viscosities[below]), math.log(self.viscosities[above])
        return 1e-6 * math.exp(low + share * (high - low))

    def diameter(self, kelvin, carried_on=False):
        """The diameter in angstrom of the hard spheres of this mass that
        have, to the first term of the theory, that viscosity at that
        temperature. The unit of time of a gas is taken from it."""
        mass = self.mass * ATOMIC_MASS
        square = 5.0 / 16.0 * math.sqrt(math.pi * mass * BOLTZMANN * kelvin) / (math.pi * self.viscosity(kelvin, carried_on))
        return 1e10 * math.sqrt(square)


# ------------------------------------------------------------------ nitrogen
#
# Two atoms of nitrogen 14, 1.1014 angstrom apart (the paper, Section 2).
# The deepest place of the well of the version B, as the paper prints it:
# the centres 3.9954 angstrom apart, both axes at 50.13 degrees to the line
# between them and in one plane, 157.14 kelvin deep. The version A has
# 3.9938 angstrom, 50.08 degrees and 158.54 kelvin.
#
# The constants are those of the version B, digit for digit as the
# supplement of the paper has them (its text file, tmph_a_726379). The
# supplement says that the viscosity it tabulates was calculated with that
# version, which the paper calls the adjusted one.
MASS_OF_NITROGEN_14 = 14.00307400443
BOND_OF_NITROGEN = 1.1014
WELL_OF_NITROGEN = (3.9954, 50.13, 50.13, 0.0, 157.14)
# The five sites: the place on the axis in angstrom, and the kind. The
# outer ones lie beyond the atoms.
SITES_OF_NITROGEN = [
    (-0.680065710389, "A"), (-0.447763006688, "B"), (0.0, "C"), (0.447763006688, "B"), (0.680065710389, "A"),
]
# The charge of each kind in the root of kelvin times angstrom, so that the
# product of two over their distance in angstrom is in kelvin.
CHARGES_OF_NITROGEN = {"A": -832.77884541, "B": 1601.24507755, "C": -1536.93246428}
# For each two kinds: A in kelvin, alpha and b in one over angstrom, C6 in
# kelvin times angstrom to the sixth; nitrogen has no term in R^-8. Some of
# A and of C6 are negative: only the sum over the sites is an energy.
PAIRS_OF_NITROGEN = {
    ("A", "A"): (0.973347918383e7, 3.06144571072, 2.58031350518, 0.298807116692e7, 0.0),
    ("A", "B"): (-0.954555977809e7, 2.58710992361, 3.45760438302, -0.608284467163e7, 0.0),
    ("A", "C"): (0.122158259267e8, 2.96686681629, 2.46746232590, 0.490318811890e7, 0.0),
    ("B", "B"): (0.299460243665e7, 2.15319940621, 2.42577961527, 0.146889670654e8, 0.0),
    ("B", "C"): (-0.819908034347e7, 2.84661195657, 2.02508542307, -0.129841807274e8, 0.0),
    ("C", "C"): (0.163947777734e8, 2.99548316813, 1.97117981681, 0.107874613877e8, 0.0),
}
# The viscosity that the paper calculated for stiff rotors with this force,
# in micropascal seconds by kelvin: 58 of the 204 lines of the supplement,
# those of the matrix among them. A straight line between two of them in
# the logarithms is within 2.1 parts in ten thousand of every line of the
# supplement (held against all 204 when they were typed in, on 20 December
# 2026). The supplement recommends adding 0.3% to these for the
# values of reference; that is not done here, since the gas of this
# folder is to have the viscosity of the force and not that of nature.
VISCOSITY_OF_NITROGEN = {
    70: 4.733, 75: 5.062, 80: 5.392, 85: 5.723, 90: 6.055, 95: 6.386,
    100: 6.715, 105: 7.044, 110: 7.371, 120: 8.018, 125: 8.338, 135: 8.970,
    140: 9.282, 150: 9.896, 160: 10.499, 170: 11.089, 185: 11.952, 200: 12.788,
    210: 13.331, 225: 14.126, 240: 14.898, 250: 15.400, 260: 15.894, 273.15: 16.530,
    285: 17.091, 298.15: 17.701, 300: 17.786, 315: 18.465, 330: 19.129, 350: 19.993,
    375: 21.041, 400: 22.057, 450: 24.005, 500: 25.857, 550: 27.630, 600: 29.336,
    650: 30.982, 700: 32.578, 800: 35.639, 900: 38.557, 950: 39.970, 1000: 41.356,
    1060: 42.986, 1100: 44.054, 1200: 46.669, 1300: 49.209, 1400: 51.684, 1500: 54.102,
    1600: 56.464, 1800: 61.055, 2000: 65.487, 2200: 69.786, 2400: 73.966, 2500: 76.017,
    2600: 78.044, 2800: 82.029, 2900: 83.991, 3000: 85.934,
}
# Sixteen of the 408 places at which the supplement prints the energy of the
# fitted force: the distance of the centres in angstrom, the three angles in
# degrees, the energy in kelvin. Every constant above, a ten-thousandth off,
# moves one of them by more than its last digit (molecule_checks.py). All
# 408 were held against the constants when they were typed in: the worst
# is off by 5.0e-04 kelvin, half of the last digit printed.
ENERGIES_OF_NITROGEN = [
    (5.50, 90.0, 90.0, 0.0, -13.924),
    (3.50, 90.0, 90.0, 90.0, -117.947),
    (7.00, 90.0, 45.0, 0.0, -5.267),
    (4.00, 90.0, 45.0, 90.0, -139.334),
    (2.50, 45.0, 45.0, 0.0, 18615.332),
    (4.75, 45.0, 45.0, 45.0, -87.864),
    (3.00, 45.0, 45.0, 135.0, 5790.067),
    (5.50, 45.0, 45.0, 180.0, -19.235),
    (4.25, 0.0, 0.0, 0.0, 175.616),
    (2.50, 67.5, 67.5, 67.5, 7069.614),
    (4.75, 67.5, 67.5, 112.5, -53.227),
    (3.00, 67.5, 22.5, 22.5, 3716.615),
    (5.50, 67.5, 22.5, 67.5, -36.373),
    (3.50, 67.5, 22.5, 157.5, 533.364),
    (8.00, 22.5, 22.5, 22.5, -2.028),
    (4.75, 22.5, 22.5, 112.5, -52.703),
]


def nitrogen():
    """Nitrogen by the force of Hellmann (2013), version B."""
    if SITES_OF_NITROGEN is None or CHARGES_OF_NITROGEN is None or PAIRS_OF_NITROGEN is None:
        raise NotInYet(
            "the constants of the force of nitrogen are in the supplement of Hellmann's paper "
            "(doi:10.1080/00268976.2012.726379) and are not typed into molecule_force.py yet"
        )
    half = 0.5 * BOND_OF_NITROGEN
    molecule = Molecule(
        "nitrogen", [(MASS_OF_NITROGEN_14, -half), (MASS_OF_NITROGEN_14, half)], SITES_OF_NITROGEN,
        CHARGES_OF_NITROGEN, PAIRS_OF_NITROGEN, WELL_OF_NITROGEN[4], WELL_OF_NITROGEN,
        VISCOSITY_OF_NITROGEN, coulomb=1.0,
    )
    molecule.energies = ENERGIES_OF_NITROGEN
    return molecule


# ------------------------------------------------------------ carbon dioxide
#
# An atom of carbon 12 between two of oxygen 16, each 1.1625 angstrom from
# it (the paper, Section 2.1). The deepest place of the well of the version
# B (its Table 1): the centres 3.533 angstrom apart, both axes at 58.60
# degrees and in one plane, 723.5 kelvin deep. The routine of the supplement
# says that it gives -723.480 kelvin at that place, and that is the depth
# kept here. The version A has 3.530 angstrom, 58.64 degrees and 724.525
# kelvin.
#
# The constants are those of the version B, digit for digit as the Fortran
# routine of the supplement has them (CO2_CO2_pot.f90; read out of it by a
# program and not typed by hand, on 20 December 2026). The version B is the
# one that the paper improved by the measured second virial coefficient,
# and the one whose viscosity its supplement tabulates (its Section 4; that
# of the version A is within 0.02% of it at every temperature).
#
# The other file of the supplement (its text file, mmc1) prints the same
# constants, the energies of the fitted force at its 1229 places and the
# viscosity. Its constants of the version B are those of the routine, and
# the constants here give all 1229 of its energies to half of the last
# digit printed (the worst is off by 5.0e-04 kelvin; held against the
# column of the version A they are off by 609 kelvin).
MASS_OF_CARBON_12 = 12.0
MASS_OF_OXYGEN_16 = 15.99491461957
BOND_OF_CARBON_DIOXIDE = 1.1625
WELL_OF_CARBON_DIOXIDE = (3.533, 58.60, 58.60, 0.0, 723.480)
# The seven sites: the place on the axis in angstrom, and the kind. The
# kind B lies a little beyond each atom of oxygen and the kind A beyond
# that; the kind C is near the middle and the kind D at it.
SITES_OF_CARBON_DIOXIDE = [
    (-0.128741781626e+01, "A"), (-0.118192825424e+01, "B"), (-0.186078491659e+00, "C"), (0.0, "D"),
    (0.186078491659e+00, "C"), (0.118192825424e+01, "B"), (0.128741781626e+01, "A"),
]
# The charge of each kind in the root of kelvin times angstrom, as those of
# nitrogen are.
CHARGES_OF_CARBON_DIOXIDE = {
    "A": -0.197417207828e+03, "B": 0.168070083318e+03, "C": -0.255964083227e+04, "D": 0.517797591356e+04,
}
# For each two kinds: A in kelvin, alpha and b in one over angstrom, C6 in
# kelvin times angstrom to the sixth, C8 in kelvin times angstrom to the
# eighth. Some of them are negative: only the sum over the sites is an
# energy.
PAIRS_OF_CARBON_DIOXIDE = {
    ("A", "A"): (-0.247910365353e+07, 0.208319218048e+01, 0.314980106637e+01, -0.306747626563e+08, 0.211522217149e+09),
    ("A", "B"): (0.659160470472e+07, 0.316681447768e+01, 0.246903752251e+01, 0.698469835305e+08, -0.810638994730e+09),
    ("A", "C"): (-0.197776308389e+08, 0.246163539534e+01, 0.157103563097e+01, -0.143806191593e+09, 0.355929066714e+10),
    ("A", "D"): (0.384165630648e+08, 0.248589087370e+01, 0.189845841233e+01, 0.121226824365e+09, -0.286891373977e+10),
    ("B", "B"): (-0.124570324466e+07, 0.167813668662e+01, 0.214451960163e+01, -0.109398472925e+09, 0.114677667224e+10),
    ("B", "C"): (0.451317323034e+08, 0.265969570294e+01, 0.146843191121e+01, 0.811702881095e+08, -0.210805303525e+10),
    ("B", "D"): (-0.116048612008e+09, 0.277169644514e+01, 0.414021127755e+01, 0.263241896284e+08, -0.173569859005e+09),
    ("C", "C"): (-0.103079402689e+08, 0.298535796569e+01, 0.272634741238e+01, 0.126349448908e+09, -0.496759975158e+09),
    ("C", "D"): (0.340824968085e+08, 0.275870881239e+01, 0.244815795987e+01, -0.285769208067e+09, 0.122323855871e+10),
    ("D", "D"): (-0.915027698701e+08, 0.287267355769e+01, 0.227614875317e+01, 0.551179708953e+09, -0.131218053988e+10),
}
# The viscosity that the paper calculated for stiff rotors with this force,
# in micropascal seconds by kelvin: all 173 lines of the supplement, read
# out of it by a program. The supplement recommends adding 0.55% to these
# for the values of reference; that is not done here, since the gas of this
# folder is to have the viscosity of the force and not that of nature.
VISCOSITY_OF_CARBON_DIOXIDE = {
    150: 7.687, 155: 7.924, 160: 8.162, 165: 8.401, 170: 8.640, 175: 8.880,
    180: 9.121, 185: 9.362, 190: 9.603, 195: 9.845, 200: 10.087, 205: 10.329,
    210: 10.571, 215: 10.814, 220: 11.056, 225: 11.299, 230: 11.542, 235: 11.784,
    240: 12.027, 245: 12.269, 250: 12.511, 255: 12.753, 260: 12.995, 265: 13.236,
    270: 13.477, 273.15: 13.628, 275: 13.717, 280: 13.957, 285: 14.196, 290: 14.435,
    295: 14.674, 298.15: 14.824, 300: 14.911, 305: 15.149, 310: 15.385, 315: 15.621,
    320: 15.856, 325: 16.091, 330: 16.325, 335: 16.558, 340: 16.790, 345: 17.022,
    350: 17.252, 355: 17.482, 360: 17.712, 365: 17.940, 370: 18.168, 375: 18.394,
    380: 18.620, 385: 18.845, 390: 19.069, 395: 19.293, 400: 19.515, 405: 19.737,
    410: 19.957, 415: 20.177, 420: 20.396, 425: 20.614, 430: 20.831, 435: 21.048,
    440: 21.263, 445: 21.478, 450: 21.691, 455: 21.904, 460: 22.116, 465: 22.327,
    470: 22.537, 475: 22.747, 480: 22.955, 485: 23.162, 490: 23.369, 495: 23.575,
    500: 23.780, 510: 24.188, 520: 24.592, 530: 24.993, 540: 25.390, 550: 25.785,
    560: 26.176, 570: 26.565, 580: 26.949, 590: 27.332, 600: 27.711, 610: 28.087,
    620: 28.461, 630: 28.831, 640: 29.199, 650: 29.564, 660: 29.926, 670: 30.286,
    680: 30.643, 690: 30.997, 700: 31.349, 710: 31.699, 720: 32.046, 730: 32.391,
    740: 32.733, 750: 33.074, 760: 33.412, 770: 33.748, 780: 34.082, 790: 34.413,
    800: 34.743, 810: 35.070, 820: 35.396, 830: 35.719, 840: 36.041, 850: 36.360,
    860: 36.678, 870: 36.995, 880: 37.309, 890: 37.622, 900: 37.932, 910: 38.241,
    920: 38.549, 930: 38.854, 940: 39.158, 950: 39.461, 960: 39.762, 970: 40.062,
    980: 40.360, 990: 40.656, 1000: 40.951, 1020: 41.537, 1040: 42.117, 1060: 42.693,
    1080: 43.263, 1100: 43.827, 1120: 44.387, 1140: 44.943, 1160: 45.494, 1180: 46.040,
    1200: 46.582, 1220: 47.120, 1240: 47.652, 1260: 48.182, 1280: 48.709, 1300: 49.231,
    1320: 49.749, 1340: 50.264, 1360: 50.776, 1380: 51.284, 1400: 51.788, 1420: 52.290,
    1440: 52.789, 1460: 53.284, 1480: 53.777, 1500: 54.267, 1520: 54.753, 1540: 55.237,
    1560: 55.718, 1580: 56.197, 1600: 56.673, 1620: 57.146, 1640: 57.617, 1660: 58.086,
    1680: 58.552, 1700: 59.017, 1720: 59.477, 1740: 59.937, 1760: 60.393, 1780: 60.849,
    1800: 61.303, 1820: 61.752, 1840: 62.201, 1860: 62.648, 1880: 63.094, 1900: 63.536,
    1920: 63.978, 1940: 64.417, 1960: 64.854, 1980: 65.289, 2000: 65.723,
}
# The one place at which the routine of the supplement says what the
# version B gives, and sixteen of the 1229 places at which its text file
# prints the energy of the fitted force (one in every 76 of its lines): the
# distance of the centres in angstrom, the three angles in degrees, the
# energy in kelvin. (With the constants of the version A in their place,
# the other line of the routine, -724.525 kelvin at 3.530 angstrom and
# 58.64 degrees, is given too: -724.52502.) All 1229 were held against the
# constants when they were typed in, on 20 December 2026.
ENERGIES_OF_CARBON_DIOXIDE = [
    (3.533, 58.60, 58.60, 0.0, -723.480),
    (12.00, 0.0, 22.5, 0.0, 1.773),
    (3.25, 22.5, 22.5, 45.0, 110890.718),
    (5.25, 22.5, 45.0, 0.0, -177.369),
    (6.50, 22.5, 45.0, 180.0, -0.802),
    (5.50, 22.5, 67.5, 135.0, -96.505),
    (4.75, 22.5, 90.0, 90.0, -321.295),
    (12.00, 45.0, 45.0, 60.0, -1.118),
    (12.00, 45.0, 45.0, 180.0, 1.344),
    (4.25, 45.0, 67.5, 90.0, -314.838),
    (3.00, 45.0, 90.0, 0.0, 5887.530),
    (5.50, 45.0, 90.0, 90.0, -82.256),
    (12.00, 67.5, 67.5, 45.0, -0.615),
    (3.50, 67.5, 67.5, 135.0, 449.744),
    (6.50, 67.5, 90.0, 0.0, 2.169),
    (2.25, 67.5, 90.0, 90.0, 12034.406),
    (4.25, 90.0, 90.0, 45.0, -30.565),
]


def carbon_dioxide():
    """Carbon dioxide by the force of Hellmann (2014), version B."""
    if SITES_OF_CARBON_DIOXIDE is None or CHARGES_OF_CARBON_DIOXIDE is None or PAIRS_OF_CARBON_DIOXIDE is None:
        raise NotInYet(
            "the constants of the force of carbon dioxide are in the supplement of Hellmann's paper "
            "(doi:10.1016/j.cplett.2014.08.057) and are not typed into molecule_force.py yet"
        )
    bond = BOND_OF_CARBON_DIOXIDE
    molecule = Molecule(
        "carbon dioxide",
        [(MASS_OF_OXYGEN_16, -bond), (MASS_OF_CARBON_12, 0.0), (MASS_OF_OXYGEN_16, bond)],
        SITES_OF_CARBON_DIOXIDE, CHARGES_OF_CARBON_DIOXIDE, PAIRS_OF_CARBON_DIOXIDE,
        WELL_OF_CARBON_DIOXIDE[4], WELL_OF_CARBON_DIOXIDE, VISCOSITY_OF_CARBON_DIOXIDE, coulomb=1.0,
    )
    molecule.energies = ENERGIES_OF_CARBON_DIOXIDE
    return molecule


# ------------------------------------------------------------ a made-up rotor
#
# For checking the machinery, and for nothing else. Its numbers were made
# up so that every kind of term is there: three kinds of site, a pair with
# a term in R^-8, pairs with none in R^-6, and charges. It is about as heavy
# and as long as nitrogen, and it is not nitrogen.
DIAMETER_OF_THE_MADE_UP_ROTOR = 3.7


def a_made_up_rotor():
    sites = [(-0.95, "outer"), (-0.55, "atom"), (0.0, "centre"), (0.55, "atom"), (0.95, "outer")]
    charges = {"atom": -0.50, "centre": 0.80, "outer": 0.10}
    pairs = {
        ("atom", "atom"): (2.2e7, 3.63, 3.2, 1.27e5, 6.0e5),
        ("atom", "centre"): (5.0e6, 3.3, 3.1, 0.0, 0.0),
        ("atom", "outer"): (1.0e5, 3.0, 3.0, 2.0e4, 0.0),
        ("centre", "centre"): (1.0e5, 3.0, 3.0, 0.0, 0.0),
        ("outer", "outer"): (3.0e4, 2.8, 2.5, 1.0e4, 0.0),
    }
    rotor = Molecule(
        "a made-up rotor", [(14.0, -0.55), (14.0, 0.55)], sites, charges, pairs, 1.0, made_up=True,
    )
    # Its deepest well, found here: there is no paper to print it.
    rotor.well = None
    found = [rotor.deepest(start=start) for start in ((4.0, 50.0, 50.0, 0.0), (3.5, 90.0, 90.0, 90.0), (4.0, 90.0, 0.0, 0.0))]
    place, depth = max(found, key=lambda one: one[1])
    rotor.depth = depth
    rotor.found = tuple(place) + (depth,)
    return rotor


MOLECULES = {"nitrogen": nitrogen, "carbon-dioxide": carbon_dioxide, "made-up": a_made_up_rotor}
