"""The flows of the experiment, their contestants, and what is measured.

The flows are those of the solver (crates/hdsmc and crates/tests), in its
units: the temperature and the number density are one where the gas is at
rest, and a molecule collides once in a unit of time there (gases.py). The
time step is the collision fraction of the flow over the bound of the
gas, which for Maxwell molecules is the collision fraction itself.

Between two planes:

  the sheared gas:        a gap of 40 in 200 cells between two walls that
                          slide at 0.3 and -0.3;
  the shear wave:         100 in 500 cells with no walls, the velocity a
                          sine of the height 0.6 at the start;
  the wall set in motion: 70 in 350 cells, at rest, over a wall that
                          slides at 0.5 from the start, with a mirror at
                          the far end;
  the heated gas:         the gap of the sheared gas between a wall at the
                          temperature 1.1 and one at 0.9, both at rest;
  the beam:               16 in 8 cells between two walls at rest, of
                          which one sends a tenth of what meets it back
                          as a beam at four thermal speeds;
  two gases left to mix:  400 in 200 cells between two mirrors, argon in
                          one half and helium in the other at the start;
  two gases adrift:       no flight; argon and helium in every cell,
                          drifting through each other.

Between two cylinders (cylinders.py): the torque that a turning inner
cylinder puts on the outer one, the rings of vortices above a critical
speed, and a mixture spun up in a cylinder filled to its axis.

A step is flight and then collisions, in turn; where the solver's test
takes half a flight, the collisions, and half a flight, so does the flow
here. The gas is so many copies of the flow side by side
(flow_kernels.h); a cell of a copy holds `per_cell` particles on average,
and the number that it holds at a step sets the collisions that it makes.
"""

import math
import os

from backends import TESTED, splitmix
from gases import ArgonAndHelium, maxwell_molecules
from layout import left_by_a_step, series_of_the_shares

PLANES, CYLINDERS, PAST_A_CYLINDER = 0, 1, 2
PERIODIC, DIFFUSE, SPECULAR = 0, 1, 2
AT_REST, SHEARED, A_WAVE, TWO_TEMPERATURES, A_SLOPE_OF_TEMPERATURE = 0, 1, 2, 3, 4
TWO_KINDS_ADRIFT, TWO_KINDS_APART, TURNING, AS_GIVEN, STREAMING = 5, 6, 7, 8, 9

# The gas of the first flows: Maxwell molecules, of the viscosity 2, whose
# stress relaxes in the time 2 and whose heat flux in the time 3.
VISCOSITY = 2.0
TIME_OF_THE_STRESS = 2.0
TIME_OF_THE_HEAT_FLUX = 3.0
# The slip of a gas at a diffuse wall, in the solver's units (test_10.rs).
SLIP = 2.81
SLIPS = {"Maxwell molecules": 2.81, "hard spheres": 1.76, "variable hard spheres": 2.22}
WIDTH_OF_A_CELL = 0.2
# The solver heats the bound of a gas between walls by this, for the gas
# that the shear warms (test_5.rs).
HEATED = 1.1

# Whether every cell begins with its plan settled (flow_kernels.h,
# settle_a_cell). It is off by default, as in the paper. The substep
# bound is enforced independently of this option. On the laptop it
# is asked for by HDSMC_SETTLED_START=1, and on Modal by `--settled`.
SETTLED_START = os.environ.get("HDSMC_SETTLED_START", "") == "1"

# How Bird's batches can be made, as (sift, blind, gather); see `Gpu`.
# With `TESTED` for the last, the pairs of a batch that the test of the
# gas turns down are taken out before the others are made, for a
# collision that costs much.
TESTED_BATCHES = (True, 0, TESTED)
WAYS_OF_THE_BATCHES = (
    (True, 0, True),
    (True, 0, False),
    (False, 0, False),
    (True, 4, False),
    (True, 8, False),
    (False, 8, False),
)
# How the rounds of a cell can be made: one thread for each pair that a
# cell may make, one for each pair that the cells do make, or one for each
# cell.
WAYS_OF_THE_ROUNDS = ("slots", "packed", "cells")
# For a gas whose collisions are followed along their path: the pairs put
# to the test first, and the same with no round waiting for its slowest
# pair, at four budgets of steps for a path.
WAYS_OF_THE_FOLLOWED = ("tested", "unwaited 0.6", "unwaited 0.8", "unwaited 1", "unwaited 1.2")


class Gap:
    """A gas between two walls, in copies: between two planes, or between
    two cylinders, where `start` is the inner radius, `length` the gap and
    `height` the length along the axis, cut into `along` layers.

    A wall is given as (what it is, its speed, its temperature). `hottest`
    is the temperature that the bound of the gas is taken at, and
    `densest` the number density that the time step is taken for, so that
    `zeta` is the collision fraction of a cell that dense. `averaged`, in
    steps, has a cell count its particles by their mean over the steps
    before, as the solver does for the rings of vortices; without it a
    cell counts one particle fewer than it holds."""

    def __init__(
        self, name, length, layers, copies, per_cell, zeta, low, high, profile, amplitude,
        gas=None, hottest=1.0, shape=PLANES, start=0.0, height=1.0, along=1, ends=PERIODIC,
        beam=(0.0, 0.0), of_the_first=0.5, drifts=(0.0, 0.0), densest=1.0, time_step=None,
        halves=False, flies=True, averaged=0, given=None,
    ):
        self.name = name
        self.shape = shape
        self.start = start
        self.length = length
        self.layers = layers
        self.height = height
        self.along = along
        self.ends = ends
        self.copies = copies
        self.per_cell = per_cell
        self.per_copy = per_cell * layers * along
        self.particles = copies * self.per_copy
        self.cells = copies * layers * along
        self.zeta = zeta
        self.low = low
        self.high = high
        self.profile = profile
        self.amplitude = amplitude
        self.width = length / layers
        self.gas = gas or maxwell_molecules()
        self.hottest = hottest
        self.beam = beam
        self.of_the_first = of_the_first
        self.drifts = drifts
        self.halves = halves
        self.flies = flies
        self.averaged = averaged
        self.given = given
        self.bound = self.gas.bound(hottest)
        self.time_step = time_step if time_step is not None else zeta / (self.bound * densest)
        # The collision fraction of a cell that holds the mean number
        # density of the flow.
        self.fraction = self.bound * self.time_step

    def numbers(self):
        """The flow as the kernels are given it (flow_kernels.h)."""
        (low_end, low_speed, low_temperature) = self.low
        (high_end, high_speed, high_temperature) = self.high
        widths = [1.0, 1.0]
        if self.gas.kinds > 1:
            widths = [1.0 / math.sqrt(m) for m in self.gas.masses]
        return [
            float(self.shape), self.start, self.length, self.width, float(self.layers), self.height,
            float(self.along), float(self.ends), float(self.per_copy), self.time_step,
            float(low_end), float(high_end), low_speed, high_speed, math.sqrt(low_temperature),
            math.sqrt(high_temperature), float(self.profile), self.amplitude, self.beam[0],
            self.beam[1], float(self.gas.kinds), widths[0], widths[1], self.of_the_first,
            self.drifts[0], self.drifts[1],
        ]

    def centre(self, layer):
        return self.start + (layer + 0.5) * self.width

    def volume(self):
        """Of one copy: over a unit of the walls between two planes."""
        if self.shape == CYLINDERS:
            outer = self.start + self.length
            return math.pi * (outer**2 - self.start**2) * self.height
        return self.length

    def of_a_particle(self):
        """The molecules that a particle stands for."""
        return self.volume() / self.per_copy


def sheared_gas(copies, per_cell, zeta, speed=0.3, gas=None, hottest=None):
    gas = gas or maxwell_molecules()
    return Gap(
        "the sheared gas", 40.0, 200, copies, per_cell, zeta, (DIFFUSE, -speed, 1.0),
        (DIFFUSE, speed, 1.0), SHEARED, 2.0 * speed, gas=gas, hottest=hottest or HEATED,
    )


def gas_sheared_half_as_fast(copies, per_cell, zeta, gas=None):
    """The sheared gas with its walls at half their speed, to see what of
    its viscosity is owed to the shear not being small."""
    return sheared_gas(copies, per_cell, zeta, 0.15, gas=gas)


def shear_wave(copies, per_cell, zeta, gas=None):
    gas = gas or maxwell_molecules()
    return Gap(
        "the shear wave", 100.0, 500, copies, per_cell, zeta, (PERIODIC, 0.0, 1.0),
        (PERIODIC, 0.0, 1.0), A_WAVE, 0.6, gas=gas, hottest=HEATED,
    )


def shorter_shear_wave(copies, per_cell, zeta, gas=None):
    """The shear wave in half its length, with cells as wide: it dies in a
    quarter of the time, for a gas whose collisions cost much. The
    correction for the length of the wave (`Wave`) is larger then: 1.6 in
    a hundred for nitrogen whose molecules are followed, where it is 0.4
    for the longer wave. Its heat flux is that of rods, by the rule of
    Eucken (gases.py), and the rest of it is that of a gas whose molecules
    do not turn, so it is itself not exact there."""
    gas = gas or maxwell_molecules()
    return Gap(
        "the shorter shear wave", 50.0, 250, copies, per_cell, zeta, (PERIODIC, 0.0, 1.0),
        (PERIODIC, 0.0, 1.0), A_WAVE, 0.6, gas=gas, hottest=HEATED,
    )


def wall_set_in_motion(copies, per_cell, zeta, gas=None):
    gas = gas or maxwell_molecules()
    return Gap(
        "the wall set in motion", 70.0, 350, copies, per_cell, zeta, (DIFFUSE, 0.5, 1.0),
        (SPECULAR, 0.0, 1.0), AT_REST, 0.0, gas=gas, hottest=HEATED,
    )


def heated_gas(copies, per_cell, zeta, gas=None, temperatures=(1.1, 0.9)):
    """The gas between a hot wall and a cold one, both at rest (Test 6)."""
    gas = gas or maxwell_molecules()
    return Gap(
        "the heated gas", 40.0, 200, copies, per_cell, zeta, (DIFFUSE, 0.0, temperatures[0]),
        (DIFFUSE, 0.0, temperatures[1]), A_SLOPE_OF_TEMPERATURE, 0.0, gas=gas,
        hottest=HEATED * max(temperatures),
    )


def beam_through_a_slab(copies, per_cell, zeta, share=0.1, speed=4.0):
    """A wall that sends a share of what meets it back as a beam, into a
    gas at rest between it and a wall like it without the beam (Test 8):
    half a flight, the collisions, and half a flight."""
    return Gap(
        "the beam", 16.0, 8, copies, per_cell, zeta, (DIFFUSE, 0.0, 1.0), (DIFFUSE, 0.0, 1.0),
        AT_REST, 0.0, beam=(share, speed), halves=True,
    )


def two_gases_left_to_mix(copies, per_cell, zeta):
    """Argon in one half of a gap between two mirrors and helium in the
    other (Test 13): half a flight, the collisions, and half a flight."""
    return Gap(
        "two gases left to mix", 400.0, 200, copies, per_cell, zeta, (SPECULAR, 0.0, 1.0),
        (SPECULAR, 0.0, 1.0), TWO_KINDS_APART, 0.0, gas=ArgonAndHelium(), halves=True,
    )


def two_gases_adrift(copies, layers, per_cell, zeta, drift=0.2):
    """Argon and helium in equal parts in every cell, drifting through
    each other with no momentum between them, and no flight (Test 7). The
    time step is the solver's, the collision fraction over the rate that
    its H-DSMC counts the pairs for; a cell holds the number density one
    with the particles that it has, as the solver's one cell does."""
    gas = ArgonAndHelium()
    m1, m2 = gas.masses
    gap = Gap(
        "two gases adrift", layers * WIDTH_OF_A_CELL, layers, copies, per_cell, zeta,
        (PERIODIC, 0.0, 1.0), (PERIODIC, 0.0, 1.0), TWO_KINDS_ADRIFT, 0.0, gas=gas,
        drifts=(drift, -drift * m1 / m2), time_step=zeta / gas.levelled_rate(), flies=False,
    )
    gap.every_particle_counts = True
    return gap


def gas_of_two_temperatures(copies, layers, per_cell, zeta, gas=None):
    """No flow: a gas hotter along x, whose stress its collisions take
    away. For checking the collisions of the cells of a flow."""
    return Gap(
        "a gas of two temperatures", layers * WIDTH_OF_A_CELL, layers, copies, per_cell, zeta,
        (PERIODIC, 0.0, 1.0), (PERIODIC, 0.0, 1.0), TWO_TEMPERATURES, 0.0, gas=gas,
    )


def gas_at_rest(copies, layers, per_cell, zeta, low, high, gas=None, flies=True):
    return Gap(
        "a gas at rest", layers * WIDTH_OF_A_CELL, layers, copies, per_cell, zeta, low, high,
        AT_REST, 0.0, gas=gas, flies=flies,
    )


FLOWS = {
    "shear": sheared_gas, "wave": shear_wave, "wall": wall_set_in_motion,
    "slow": gas_sheared_half_as_fast, "heat": heated_gas, "shorter-wave": shorter_shear_wave,
}


# ------------------------------------------------------------ contestants


# What a scheme of the stages of Runge and Kutta is told by: this and its
# order (flow_kernels.h).
STAGES = 10
# Each collision substep uses four consecutive random stream identifiers.
MAX_PARTS = (1 << 30) - 1


def what_it_is(name):
    """A contestant as (which, parts). Which it is, is 0 for Bird's scheme,
    the order for H-DSMC and Nanbu's, and `STAGES` and the order for the
    stages of Runge and Kutta made of Nanbu's steps."""
    if name.startswith("bird"):
        return 0, 1
    if name == "nanbu":
        return 1, 1
    if name.startswith("nanbu-"):
        return 1, int(name[6:])
    if name.startswith("hdsmc-"):
        # "hdsmc-3-6" is the third order with a step made in six parts.
        numbers = [int(x) for x in name[6:].split("-")]
        order = numbers[0]
        if not 1 <= order <= 3:
            raise ValueError("the cells of a flow are laid out for the orders 1 to 3")
        return order, numbers[1] if len(numbers) > 1 else 1
    if name.startswith("stages-"):
        # "stages-3-4" is the third order by stages, a step in four parts.
        numbers = [int(x) for x in name[7:].split("-")]
        if numbers[0] not in (2, 3):
            raise ValueError("the stages are those of the orders 2 and 3")
        return STAGES + numbers[0], numbers[1] if len(numbers) > 1 else 1
    raise ValueError("no contestant is called " + name)


def longest_step(name):
    """The longest collision fraction that a cell of the contestant takes."""
    which, parts = what_it_is(name)
    return math.inf if which == 0 else parts * longest_part(which)


def longest_part(which):
    """The longest collision fraction of one part of a step: that of
    Nanbu's scheme where the rounds are steps of it."""
    return 1.0 if which >= STAGES else 2.0 / (which + 1)


def numbers_of_a_scheme(name, gap):
    """The scheme as the kernels are given it (flow_kernels.h)."""
    order, parts = what_it_is(name)
    counted = gap.per_cell - 1 if getattr(gap, "every_particle_counts", False) else gap.per_cell
    if not 1 <= parts <= MAX_PARTS or counted <= 0:
        raise ValueError("invalid substep count or reference occupancy")
    if not math.isfinite(gap.fraction) or gap.fraction < 0:
        raise ValueError("collision fraction must be finite and nonnegative")
    if not math.isfinite(gap.averaged) or (gap.averaged != 0 and gap.averaged < 1):
        raise ValueError("occupancy averaging requires at least one step")
    numbers = [float(order), gap.fraction / counted, float(parts)]
    series = series_of_the_shares(order) if 0 < order < STAGES else []
    for j in (1, 2, 3):
        row = list(series[j]) if j < len(series) else []
        numbers.extend(row + [0.0] * (4 - len(row)))
    rings = {PLANES: 0, CYLINDERS: gap.layers, PAST_A_CYLINDER: -1}[gap.shape]
    numbers.extend([
        float(gap.averaged), float(rings), gap.start, gap.width, gap.start + 0.5 * gap.length,
        float(gap.per_cell), 1.0 if SETTLED_START else 0.0,
    ])
    if gap.shape == PAST_A_CYLINDER:
        numbers.extend(gap.rooms)
    return numbers


class BirdInAFlow:
    """Bird's scheme in the cells of a flow. `batches` is how the pairs of
    all the cells are made at once; without it one thread makes the pairs
    of one cell in turn. The two leave the same gas, to the last bit.
    `most` cuts the pairs of a cell short, for timing a part of a step."""

    def __init__(self, backend, cost, batches=None, most=None):
        self.backend = backend
        self.cost = cost
        self.batches = batches
        self.most = most
        self.last_batches = []
        self.pairs = 0

    def collide(self, step, clock=None):
        backend = self.backend
        backend.plan()
        self.pairs = backend.pairs_of_bird()
        if clock:
            clock("plan")
        if self.batches is None:
            if self.most is None:
                backend.bird_by_cell(step, self.cost)
            else:
                backend.bird_by_cell(step, self.cost, self.most)
            if clock:
                clock("collide")
        else:
            sift, blind, gather = self.batches
            self.last_batches = backend.bird_in_batches_of_a_flow(
                self.pairs, step, self.cost, sift=sift, blind=blind, gather=gather, clock=clock
            )
            if clock:
                clock("collide")


class RoundsInAFlow:
    """H-DSMC of the orders 1 to 3 in the cells of a flow; the order 1 is
    Nanbu's scheme, and `parts` makes a step in that many shorter ones.
    With `STAGES` in its order it is the stages of Runge and Kutta.

    By "slots" the pairs of a round are made at once over all the cells,
    one thread to a pair, each cell with as many threads as the cell of
    the most pairs, which suits large cells. By "packed" it is the same
    with no thread left without a pair: each finds its cell among the
    pairs counted up, which suits a costly collision, where an idle thread
    waits for those beside it. By "tested" the pairs of a round are first
    asked whether they pass the test of the gas, and only those that do
    are handed to the threads that make them: for a costly collision in a
    gas that turns pairs down. By "unwaited" it is the same, and the path
    of a pair is given `budget` steps in its round: a pair that needs more
    is carried, and gone on with beside the rounds that follow, so that no
    round waits for its slowest pair (flow_kernels.h). By "cells" one
    thread makes all the rounds of one cell, which suits small ones. They
    all leave the same gas, to the last bit."""

    def __init__(self, backend, cost, seed, order, parts=1, by="slots", budget=0):
        self.backend = backend
        self.cost = cost
        self.seed = seed
        self.order = order
        self.parts = parts
        self.by = by
        self.budget = budget
        self.turns_at_the_end = 0

    def collide(self, step, clock=None):
        backend = self.backend
        key = splitmix(splitmix(self.seed) ^ step)
        # Use one count across the domain, recomputed after every flight.
        # Changing PARTS in place preserves the residuals and the running means.
        parts = max(self.parts, backend.required_parts())
        if parts > MAX_PARTS:
            raise ValueError("invalid local collision fraction or too many substeps")
        if parts != backend.active_parts:
            backend.scheme[2] = float(parts)
            backend.active_parts = parts
        if self.by == "cells":
            backend.rounds_by_cell(key, step, self.cost)
            if clock:
                clock("collide")
            return
        for part in range(parts):
            backend.plan()
            if clock:
                clock("plan")
            for number, column in zip(range(1, self.order % STAGES + 1), (0, 1, 3)):
                if self.by == "packed":
                    total = backend.pairs_before(column)
                    if total:
                        backend.round_packed(self.order, number, total, key, part, step, self.cost)
                elif self.by == "tested":
                    total = backend.pairs_before(column)
                    if total:
                        backend.round_tested(self.order, number, total, key, part, step, self.cost)
                elif self.by == "unwaited":
                    total = backend.pairs_before(column)
                    if total:
                        backend.round_unwaited(
                            self.order, number, total, key, part, step, self.cost, self.budget
                        )
                else:
                    slots = backend.most(column)
                    if slots:
                        backend.round(self.order, number, slots, key, part, step, self.cost)
                if clock:
                    clock("round %d" % number)
        if self.by == "unwaited":
            self.turns_at_the_end = backend.make_the_carried(step, self.cost)
            if clock:
                clock("the carried")


def rounds_in_a_way(backend, cost, seed, order, parts, way, gas):
    """The rounds of a contestant, made in one of their ways. The way
    "unwaited 1.5" gives the path of a pair one and a half times the steps
    of a straight path through the middle of the reach of its gas."""
    if way.startswith("unwaited"):
        words = way.split()
        factor = float(words[1]) if len(words) > 1 else 1.5
        budget = max(1, int(factor * 2.0 * gas.reach / gas.stride))
        return RoundsInAFlow(backend, cost, seed, order, parts, by="unwaited", budget=budget)
    return RoundsInAFlow(backend, cost, seed, order, parts, by=way)


class Flow:
    """One contestant on one flow, from its start."""

    def __init__(self, backend, gap, name, cost=1, seed=1, how=None, most=None):
        self.backend = backend
        self.gap = gap
        self.name = name
        backend.set_gas(gap.gas.numbers(gap.hottest))
        backend.set_flow(gap.numbers(), gap.cells)
        backend.start_flow(seed, gap.given)
        backend.set_scheme(numbers_of_a_scheme(name, gap))
        order, parts = what_it_is(name)
        if name == "bird-cells":
            self.scheme = BirdInAFlow(backend, cost, most=most)
        elif name == "bird-batches":
            self.scheme = BirdInAFlow(backend, cost, batches=how or (True, 0, False))
        else:
            self.scheme = rounds_in_a_way(backend, cost, seed, order, parts, how or "slots", gap.gas)
        self.steps = 0
        self.sent = 0
        self.steps_with_extra_parts = 0
        self.max_parts = 0

    def _fly(self, tag, clock, time_step=None):
        self.backend.move(tag, clock, time_step)
        if self.gap.beam[0] > 0.0:
            self.sent += self.backend.sent()

    def step(self, clock=None, between=None, after=None):
        """Flight, and then collisions; `between` is called just before
        the collisions and `after` just after them. Where the flow takes
        its flight in two halves, the collisions are between the two."""
        self.steps += 1
        gap = self.gap
        if gap.halves:
            self._fly(2 * self.steps, clock, 0.5 * gap.time_step)
        elif gap.flies:
            self._fly(self.steps, clock)
        if between:
            between()
        self.scheme.collide(self.steps, clock)
        if isinstance(self.scheme, RoundsInAFlow):
            self.max_parts = max(self.max_parts, self.backend.active_parts)
            if self.backend.active_parts > self.scheme.parts:
                self.steps_with_extra_parts += 1
        if after:
            after()
        if gap.halves:
            self._fly(2 * self.steps + 1, clock, 0.5 * gap.time_step)

    def counted(self):
        """The collisions made, those never made, and those of cells that
        were over the longest step of their order."""
        backend = self.backend
        counts = {
            "collisions": backend.kept_in_all(6),
            "not_made": backend.kept_in_all(4),
            "over_the_longest_step": backend.kept_in_all(5),
        }
        if isinstance(self.scheme, RoundsInAFlow):
            counts["max_substeps"] = self.max_parts
            counts["steps_with_extra_substeps"] = self.steps_with_extra_parts
        return counts


# --------------------------------------------------------------- measured


def slope(xs, ys):
    """The slope of the straight line that fits `ys` against `xs` best."""
    n = len(xs)
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    above = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    below = sum((x - mean_x) ** 2 for x in xs)
    return above / below


def added(sums, more):
    if sums is None:
        return [list(row) for row in more]
    return [[a + b for a, b in zip(row, other)] for row, other in zip(sums, more)]


def profile_of(sums):
    """For each layer, from its sums: the particles, the velocity along y
    and the temperature, which is the mean over the three axes of the mean
    square of the velocity about that of the layer."""
    out = []
    for n, vx, vy, vz, xx, rest in (row[:6] for row in sums):
        if n <= 0:
            out.append((0.0, 0.0, 1.0))
            continue
        about = (xx + rest) / n - (vx * vx + vy * vy + vz * vz) / (n * n)
        out.append((n, vy / n, about / 3.0))
    return out


def totals(sums):
    """The whole gas: its particles, its velocity, and its energy for each
    particle."""
    n = sum(row[0] for row in sums)
    return {
        "particles": n,
        "velocity": [sum(row[m] for row in sums) / n for m in (1, 2, 3)],
        "energy": sum(row[4] + row[5] for row in sums) / n,
        "anisotropy": sum(row[4] - 0.5 * row[5] for row in sums) / n,
    }


def turning_of(sums):
    """Of a gas of molecules that turn (kernels.h): the temperature of its
    flight about no velocity, that of its turning, and its energy for
    each particle, of the flight and the turning together. A rod flies
    three ways and turns two."""
    n = sum(row[0] for row in sums)
    flight = sum(row[4] + row[5] for row in sums) / n
    turning = sum(row[10] for row in sums) / n
    return {"flight": flight / 3.0, "turning": turning, "energy": 0.5 * flight + turning}


def viscosity_of_the_sheared_gas(sums, before, gap, looks):
    """The viscosity of the gas, over that of the theory, from the sums of
    the layers added up over `looks` looks at the steady flow: `sums` as
    the collisions of a step left the gas, and `before` as its flight left
    it, before those collisions.

    The stress is the momentum along y that the particles carry along x.
    Flight builds the stress of a layer up, as particles come to it from
    layers that move otherwise, and the collisions take a part of it away;
    what crosses a plane over a step is the mean of the two, so the stress
    is the mean of the sum of vx vy before the collisions and after them.
    It is taken over the gap but for a twentieth at each wall. The gas is
    a little warmer in the middle, where the shear heats it, and its
    viscosity goes as a power of its temperature (one for Maxwell
    molecules): so the velocity is fitted with a straight line against the
    integral of dx over that power of T over the middle half of the gap,
    as the solver fits it."""
    layers = gap.layers
    profile = profile_of(sums)
    edge = layers // 20
    inside = range(edge, layers - edge)
    stress = (
        0.5 * sum(sums[l][6] + before[l][6] for l in inside)
        * gap.length / (gap.per_copy * gap.copies * looks)
        / (len(inside) * gap.width)
    )
    along = []
    so_far = 0.0
    for _, _, temperature in profile:
        along.append(so_far + 0.5 * gap.width / temperature**gap.gas.omega)
        so_far += gap.width / temperature**gap.gas.omega
    middle = range(layers // 4, layers - layers // 4)
    against = slope([along[l] for l in middle], [profile[l][1] for l in middle])
    return -stress / against / gap.gas.viscosity


def height_of_the_wave(sums, gap):
    """Twice the mean of vy sin(kx), from the sums of the layers."""
    k = 2.0 * math.pi / gap.length
    return 2.0 * sum(row[2] * math.sin(k * gap.centre(l)) for l, row in enumerate(sums)) / sum(row[0] for row in sums)


def rate_of_a_wave_over_that_of_a_long_one(k, stress, heat):
    """The rate at which a shear wave of the wave number `k` dies, over
    that of a wave so long that the gas has only its viscosity, for the
    times in which its stress and its heat flux relax: the solver's
    correction for the length of the wave (test_5.rs)."""
    k2 = k * k
    held = 1.0 / stress + 16.0 / 15.0 * stress * k2

    def of(rate):
        return rate + held + 0.4 * k2 / (rate + 1.0 / heat) + k2 / rate

    def slope_of(rate):
        return 1.0 - 0.4 * k2 / ((rate + 1.0 / heat) ** 2) - k2 / (rate * rate)

    rate = -stress * k2
    for _ in range(50):
        rate -= of(rate) / slope_of(rate)
    return -rate / (stress * k2)


class Wave:
    """The viscosity from a shear wave that dies, as the solver takes it:
    the wave is looked at once in a mean collision time, and from ten
    relaxation times of the stress on, the logarithm of its height is
    fitted against the integral of the temperature over the time, which
    rises as the wave warms the gas."""

    def __init__(self, gap, height):
        self.gap = gap
        self.k = 2.0 * math.pi / gap.length
        self.start = height
        self.before = self._warmth(height)
        self.warmed = 0.0
        self.along = []
        self.logs = []
        self.since = 10.0 * gap.gas.time_of_the_stress
        self.until = self.since + 1.0 / (gap.gas.viscosity * self.k**2)
        self.every = max(1, int(round(1.0 / gap.time_step)))
        self.steps = int(math.ceil(self.until / gap.time_step))

    def _warmth(self, height):
        # A quarter of the square of the height is the energy of the wave
        # for each particle. Atoms hold it three ways, and molecules that
        # turn (kernels.h) five.
        ways = 10.0 if getattr(self.gap.gas, "turns", False) else 6.0
        return 1.0 + (self.start**2 - height**2) / ways

    def look(self, step, height):
        if height <= 0.0:
            raise ValueError("the shear wave died into its noise: it needs more particles")
        now = self._warmth(height)
        self.warmed += 0.5 * (self.before**self.gap.gas.omega + now**self.gap.gas.omega) * self.every * self.gap.time_step
        self.before = now
        if step * self.gap.time_step >= self.since:
            self.along.append(self.warmed)
            self.logs.append(math.log(height))

    def viscosity(self):
        """Over that of the theory."""
        rate = -slope(self.along, self.logs)
        gas = self.gap.gas
        long_wave = rate_of_a_wave_over_that_of_a_long_one(self.k, gas.time_of_the_stress, gas.time_of_the_heat_flux)
        return rate / (self.k**2 * long_wave) / gas.viscosity


def left_of(name, zeta, rate):
    """What one step of a contestant leaves of a quantity that relaxes
    `rate` times as fast as the particles collide."""
    which, parts = what_it_is(name)
    if which == 0:
        return math.exp(-rate * zeta)
    # The stages of an order leave what H-DSMC of that order leaves.
    return left_by_a_step(which % STAGES, zeta / parts, rate) ** parts


def coefficient_by_the_step(name, zeta, rate):
    """The viscosity (at the rate 1/2) or the heat conduction (at 1/3)
    that a contestant gives the gas at a step, over the true one: with `x`
    the step in relaxation times and `r` what a step leaves,
    (x / 2) (1 + r) / (1 - r)."""
    x = rate * zeta
    r = left_of(name, zeta, rate)
    return 0.5 * x * (1.0 + r) / (1.0 - r)


def viscosity_of_a_wave_by_the_step(name, gap):
    """What a contestant is to give for the shear wave: the viscosity of
    its step, with the correction for the length of the wave at the times
    in which its stress and its heat flux relax at that step, over the
    correction that was taken out."""
    k = 2.0 * math.pi / gap.length
    gas = gap.gas
    of_the_stress = coefficient_by_the_step(name, gap.time_step, 1.0 / gas.time_of_the_stress)
    of_the_heat = coefficient_by_the_step(name, gap.time_step, 1.0 / gas.time_of_the_heat_flux)
    return (
        of_the_stress
        * rate_of_a_wave_over_that_of_a_long_one(k, gas.time_of_the_stress * of_the_stress, gas.time_of_the_heat_flux * of_the_heat)
        / rate_of_a_wave_over_that_of_a_long_one(k, gas.time_of_the_stress, gas.time_of_the_heat_flux)
    )


def _exp_times_erfc(a, z):
    if z < 20.0:
        return math.exp(a) * math.erfc(z)
    return math.exp(a - z * z) / (z * math.sqrt(math.pi)) * (1.0 - 0.5 / (z * z))


def velocity_over_a_sliding_wall(x, time, viscosity=VISCOSITY, slip=SLIP):
    """The velocity of the gas at the height `x`, over that of the wall."""
    spread = math.sqrt(viscosity * time)
    eta = 0.5 * x / spread
    behind = spread / slip
    return math.erfc(eta) - _exp_times_erfc(x / slip + behind * behind, eta + behind)


def momentum_over_a_sliding_wall(time, viscosity=VISCOSITY, slip=SLIP):
    """The momentum that the wall has given the gas, for a unit of its
    density and of the speed of the wall."""
    spread = math.sqrt(viscosity * time)
    behind = spread / slip
    return 2.0 * spread / math.sqrt(math.pi) - slip * (1.0 - _exp_times_erfc(behind * behind, behind))


def momentum_of_the_gas(sums, gap):
    """The momentum along y of the gas over a unit of the wall, over the
    speed of the wall."""
    return sum(row[2] for row in sums) * gap.length / (gap.per_copy * gap.copies) / gap.low[1]


def velocity_in_layers(sums, gap, thickness=2.0):
    """The velocity along y over that of the wall, in layers of the
    thickness given, as (the middle of the layer, the velocity)."""
    each = max(1, int(round(thickness / gap.width)))
    out = []
    for begins in range(0, gap.layers, each):
        rows = sums[begins : begins + each]
        n = sum(row[0] for row in rows)
        out.append(((begins + 0.5 * len(rows)) * gap.width, sum(row[2] for row in rows) / n / gap.low[1]))
    return out


# ------------------------------------------- the heated gas and the beam


def conduction_of_the_heated_gas(sums, before, gap, looks):
    """The heat conduction of the gas, over that of the theory, from the
    sums of the layers added up over `looks` looks at the steady flow, as
    the collisions of a step left the gas and as its flight left it.

    The heat flux is the energy that the particles carry along x, and as
    with the stress of the sheared gas what crosses a plane over a step is
    the mean of the two. It is taken over the gap but for a twentieth at
    each wall. The conduction goes as a power of the temperature, so the
    temperature to that power and one more is fitted with a straight line
    over the middle half of the gap, as the solver fits it."""
    layers = gap.layers
    omega = gap.gas.omega
    edge = layers // 20
    inside = range(edge, layers - edge)
    flux = (
        0.25 * sum(sums[l][7] + before[l][7] for l in inside)
        * gap.length / (gap.per_copy * gap.copies * looks)
        / (len(inside) * gap.width)
    )
    profile = profile_of(sums)
    middle = range(layers // 4, layers - layers // 4)
    against = slope([gap.centre(l) for l in middle], [profile[l][2] ** (omega + 1.0) for l in middle])
    return -(omega + 1.0) * flux / against / gap.gas.conduction


def share_of_the_beam(sums, sent, gap, elapsed):
    """For each cell, the particles of the beam that have not collided,
    over what the wall sends: their number in the cell at a look, times
    the speed of the beam over the width of the cell, over the particles
    that the wall sent in a unit of time. `sums` is added up over the
    looks, and `sent` and `elapsed` are of the time looked at."""
    looks = sum(row[0] for row in sums) / gap.particles
    speed = gap.beam[1]
    return [row[8] / looks * speed * elapsed / (gap.width * sent) for row in sums]


def number_density_of_the_layers(sums, gap):
    looks = sum(row[0] for row in sums) / gap.particles
    return [row[0] / looks / (gap.per_cell * gap.copies) for row in sums]


def share_of_the_beam_by_the_law(density, gap):
    """What is left of a beam at the depth of each cell in a gas of the
    number density given cell by cell: the mean over the cell of
    exp(-depth), with the depth counted in free paths of the beam."""
    speed = gap.beam[1]
    out = []
    depth = 0.0
    for n in density:
        thick = n * gap.width / speed
        out.append(math.exp(-depth) * (1.0 - math.exp(-thick)) / thick)
        depth += thick
    return out


def share_of_the_beam_by_the_steps(name, density, gap):
    """What a contestant is to leave of the beam in each cell: a particle
    at a depth has been through the collisions of the cells that it was in
    at each step since it left the wall, half a flight back, a flight and
    a half back, and so on (test_8.rs)."""
    speed = gap.beam[1]
    flight = speed * gap.time_step
    left = [left_of(name, max(n - 1.0 / gap.per_cell, 0.0) * gap.fraction, 1.0) for n in density]
    out = []
    places = 64
    for cell in range(gap.layers):
        total = 0.0
        for place in range(places):
            depth = (cell + (place + 0.5) / places) * gap.width
            share = 1.0
            back = 0.5 * flight
            while back <= depth:
                share *= left[min(gap.layers - 1, int((depth - back) / gap.width))]
                back += flight
            total += share
        out.append(total / places)
    return out
