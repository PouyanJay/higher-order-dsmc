"""The flows between two cylinders, and what is measured of them.

They are those of the solver's Tests 9, 11 and 12 (crates/tests), in its
units, with Kuhlthau's cylinders:

  the torque:   air as variable hard spheres between an inner cylinder
                that turns and an outer one at rest, in 200 shells along
                the radius; the gap is 32 mean free paths;
  the vortices: the same cylinders in a gas twice as dense, in 120 shells
                by 120 layers along the axis between two mirrors, with the
                inner cylinder fast enough for rings of vortices;
  the mixture:  argon and helium in a cylinder filled to its axis, at rest
                at the start, whose wall turns: the gas is spun up, and
                the argon goes to the wall.

The equations of a viscous gas that conducts heat, with the slip and the
jump of the temperature at the walls, give the flow that the first two
start from and the torque that the first is held against
(`flow_between_cylinders`, from test_9.rs).
"""

import math

import gases
from flow import AS_GIVEN, AT_REST, CYLINDERS, DIFFUSE, PERIODIC, SPECULAR, Gap, added, coefficient_by_the_step, slope

# Kuhlthau's cylinders and gas (test_9.rs).
PRESSURE = 13.3
TEMPERATURE = 293.0
BOLTZMANN = 1.380649e-23
MASS_OF_A_MOLECULE = 4.81e-26
DIAMETER = 4.19e-10
OUTER_RADIUS = 0.0635
INNER_RADII = {"wide": 0.0508, "narrow": 0.0573}
TURNS_A_SECOND = (400.0, 800.0, 1100.0, 1400.0)
# The slip and the jump of the temperature of variable hard spheres at a
# diffuse wall, as the solver measured them (test_10.rs, test_6.rs).
SLIP = 2.22
JUMP = 4.37
# The Reynolds number at which rings of vortices set in between cylinders
# whose radii are as 0.8 to 1 (test_11.rs).
CRITICAL_REYNOLDS_NUMBER = 94.73
STRETCHES = 80
MODES = 4


def unit_of_length():
    density = PRESSURE / (BOLTZMANN * TEMPERATURE)
    path = 1.0 / (math.sqrt(2.0) * math.pi * DIAMETER**2 * density * (273.0 / TEMPERATURE) ** (gases.EXPONENT_OF_AIR - 0.5))
    return path / gases.MEAN_FREE_PATH


def kuhlthau(gap="wide"):
    """The radii of the two cylinders, in the units of the flows."""
    unit = unit_of_length()
    return INNER_RADII[gap] / unit, OUTER_RADIUS / unit


def speed_of(turns_a_second, gap="wide"):
    """The speed of the surface of the inner cylinder, in thermal speeds,
    to four places as the solver has it."""
    thermal = math.sqrt(BOLTZMANN * TEMPERATURE / MASS_OF_A_MOLECULE)
    return round(2.0 * math.pi * INNER_RADII[gap] * turns_a_second / thermal, 4)


def heated(speed):
    """The temperature that the bound of the gas is taken at."""
    return 1.1 + speed * speed / 12.0


class Fluid:
    """A gas as the equations have it: its viscosity and its heat
    conduction at the temperature one, the power of the temperature that
    they go as, and its slip and jump at a wall."""

    def __init__(self, viscosity, conduction, exponent, slip, jump):
        self.viscosity = viscosity
        self.conduction = conduction
        self.exponent = exponent
        self.slip = slip
        self.jump = jump

    @classmethod
    def of(cls, gas):
        return cls(gas.viscosity, gas.conduction, gas.omega, SLIP, JUMP)

    def by_the_step(self, name, time_step):
        """The gas as a contestant has it at a step: its viscosity and
        its conduction times what the step makes of each, and the slip
        and the jump with them."""
        of_the_viscosity = coefficient_by_the_step(name, time_step, 1.0 / self.viscosity)
        of_the_conduction = coefficient_by_the_step(name, time_step, 2.5 / self.conduction)
        return Fluid(
            self.viscosity * of_the_viscosity, self.conduction * of_the_conduction, self.exponent,
            self.slip * of_the_viscosity, self.jump * of_the_conduction,
        )


def _solve(matrix, right):
    """Three equations in three unknowns."""
    rows = [list(row) + [value] for row, value in zip(matrix, right)]
    for column in range(3):
        pivot = max(range(column, 3), key=lambda r: abs(rows[r][column]))
        rows[column], rows[pivot] = rows[pivot], rows[column]
        for r in range(3):
            if r != column:
                by = rows[r][column] / rows[column][column]
                rows[r] = [a - by * b for a, b in zip(rows[r], rows[column])]
    return [rows[r][3] / rows[r][r] for r in range(3)]


def torque_with_slip(radii, slip):
    """The torque of a slow flow of a gas that slips at the walls, over
    that of one that sticks."""
    inner, outer = radii
    return 1.0 / (1.0 + 2.0 * slip * (inner**3 + outer**3) / (inner * outer * (outer * outer - inner * inner)))


def flow_between_cylinders(fluid, radii, speed, walls=(1.0, 1.0), shells=200):
    """The steady flow of `fluid` between an inner cylinder whose surface
    has the speed `speed` and an outer one at rest, at a mean number
    density of one: the torque on a unit of height of the outer cylinder,
    and the velocity around the axis, the temperature and the number
    density in the middle of each shell.

    The angular velocity w, the temperature T, the pressure p and the gas
    inside a radius are carried from the inner cylinder to the outer; the
    torque, the energy that crosses and the pressure at the inner
    cylinder are found by Newton's method from the slip, the jump and the
    whole of the gas at the outer one."""
    inner, outer = radii
    steps = 2 * shells
    h = (outer - inner) / steps
    half_of_the_area = 0.5 * (outer * outer - inner * inner)

    def mu(t):
        return fluid.viscosity * t**fluid.exponent

    def kappa(t):
        return fluid.conduction * t**fluid.exponent

    def slip(t, p):
        return fluid.slip * math.sqrt(t) / (p * fluid.viscosity)

    def jump(t, p):
        return fluid.jump * math.sqrt(t) / (p * fluid.conduction)

    def integrate(speed, unknown):
        g, c, p = unknown
        t = walls[0]
        w = speed / inner
        for _ in range(60):
            w = speed / inner - slip(t, p) * g / inner**3
            t = walls[0] + jump(t, p) * (g * w - c) / inner

        def rates(r, y):
            w, t, p, _ = y
            return (-g / (mu(t) * r**3), (g * w - c) / (kappa(t) * r), p / t * w * w * r, p / t * r)

        y = (w, t, p, 0.0)
        points = [y]
        for step in range(steps):
            r = inner + step * h
            k1 = rates(r, y)
            k2 = rates(r + 0.5 * h, tuple(a + 0.5 * h * b for a, b in zip(y, k1)))
            k3 = rates(r + 0.5 * h, tuple(a + 0.5 * h * b for a, b in zip(y, k2)))
            k4 = rates(r + h, tuple(a + h * b for a, b in zip(y, k3)))
            y = tuple(a + h / 6.0 * (b + 2.0 * c2 + 2.0 * d + e) for a, b, c2, d, e in zip(y, k1, k2, k3, k4))
            points.append(y)
        return points

    def missed(speed, unknown):
        g, c, _ = unknown
        w, t, p, gas = integrate(speed, unknown)[steps]
        return [
            w * outer - slip(t, p) * g / (outer * outer),
            t - walls[1] + jump(t, p) * (g * w - c) / outer,
            gas - half_of_the_area,
        ]

    stages = max(1, int(math.ceil(speed / 0.25)))
    slow = 2.0 * fluid.viscosity * inner * outer * outer / (outer * outer - inner * inner) * torque_with_slip(radii, fluid.slip)
    first = speed / stages
    unknown = [slow * first, 0.5 * slow * first * first / inner, walls[0]]
    for stage in range(1, stages + 1):
        now_at = speed * stage / stages
        if stage > 1:
            faster = stage / (stage - 1)
            unknown[0] *= faster
            unknown[1] *= faster * faster
        for _ in range(40):
            now = missed(now_at, unknown)
            matrix = [[0.0] * 3 for _ in range(3)]
            for column in range(3):
                moved = list(unknown)
                by = 1e-6 * max(abs(unknown[column]), 1e-6)
                moved[column] += by
                then = missed(now_at, moved)
                for row in range(3):
                    matrix[row][column] = (then[row] - now[row]) / by
            change = _solve(matrix, now)
            unknown = [u - c for u, c in zip(unknown, change)]
            if all(abs(change[i]) <= 1e-13 * max(abs(unknown[i]), 1e-3) for i in range(3)):
                break

    points = integrate(speed, unknown)
    middles = [points[2 * shell + 1] for shell in range(shells)]
    return {
        "torque": 2.0 * math.pi * unknown[0],
        "velocity": [m[0] * (inner + (2 * shell + 1) * h) for shell, m in enumerate(middles)],
        "temperature": [m[1] for m in middles],
        "density": [m[2] / m[1] for m in middles],
    }


def given_by(between, radii):
    """The start of a flow as the kernels are given it: for each shell,
    the share of the gas inside its outer edge, the velocity around the
    axis and the thermal speed (flow_kernels.h)."""
    inner, outer = radii
    shells = len(between["density"])
    width = (outer - inner) / shells
    inside = []
    gas = 0.0
    for shell, density in enumerate(between["density"]):
        gas += density * ((inner + (shell + 1) * width) ** 2 - (inner + shell * width) ** 2)
        inside.append(gas)
    given = []
    for shell in range(shells):
        given.extend([inside[shell] / gas, between["velocity"][shell], math.sqrt(between["temperature"][shell])])
    return given


# --------------------------------------------------------------- the flows


def turning_cylinder(copies, per_cell, zeta, speed, gap="wide", shells=200):
    """The gas of the torque (Test 9): one layer, and no ends."""
    gas = gases.variable_hard_spheres()
    radii = kuhlthau(gap)
    between = flow_between_cylinders(Fluid.of(gas), radii, speed, shells=shells)
    out = Gap(
        "the torque between two cylinders", radii[1] - radii[0], shells, copies, per_cell, zeta,
        (DIFFUSE, speed, 1.0), (DIFFUSE, 0.0, 1.0), AS_GIVEN, 0.0, gas=gas, hottest=heated(speed),
        shape=CYLINDERS, start=radii[0], given=given_by(between, radii),
    )
    out.speed = speed
    out.between = between
    return out


def rings_of_vortices(copies, per_cell, zeta, speed, cells=120):
    """The gas of the vortices (Test 11): the same cylinders in a gas
    twice as dense, as high as the gap is wide, between two mirrors. A
    cell counts its particles by their mean over 200 steps."""
    gas = gases.variable_hard_spheres()
    wide = kuhlthau()
    radii = (round(2.0 * wide[0], 2), round(2.0 * wide[1], 2))
    between = flow_between_cylinders(Fluid.of(gas), radii, speed, shells=cells)
    out = Gap(
        "the vortices between two cylinders", radii[1] - radii[0], cells, copies, per_cell, zeta,
        (DIFFUSE, speed, 1.0), (DIFFUSE, 0.0, 1.0), AS_GIVEN, 0.0, gas=gas, hottest=heated(speed),
        shape=CYLINDERS, start=radii[0], height=radii[1] - radii[0], along=cells, ends=SPECULAR,
        averaged=200, given=given_by(between, radii),
    )
    out.speed = speed
    out.between = between
    return out


def mixture_spun_up(copies, per_cell, zeta, speed=1.0, radius=50.0, shells=100):
    """Argon and helium at rest in a cylinder filled to its axis, whose
    wall turns from the start (Test 12): half a flight, the collisions,
    and half a flight. The time step is taken for the gas at the wall in
    the end, which is the densest."""
    gas = gases.ArgonAndHelium()
    at_the_wall = sum(0.5 * law_of_the_end(m * speed * speed / 2.0, 1.0) for m in gas.masses)
    out = Gap(
        "a mixture spun up", radius, shells, copies, per_cell, zeta, (SPECULAR, 0.0, 1.0),
        (DIFFUSE, speed, 1.0), AT_REST, 0.0, gas=gas, shape=CYLINDERS, densest=at_the_wall,
        halves=True,
    )
    out.speed = speed
    return out


# ---------------------------------------------------------------- the torque


def carried_across(of_the_rows, gap):
    """The sum of r v_r v_theta over the gap but for a twentieth at each
    cylinder, from that of each row."""
    shells = gap.layers
    edge = shells // 20
    return sum(sum(of_the_rows[layer * shells + edge : (layer + 1) * shells - edge]) for layer in range(gap.along))


def torque_of_what_is_carried(carried, gap, looks):
    """The torque from `carried_across`, added up over `looks` looks before
    the collisions and as many after them."""
    shells = gap.layers
    across = (shells - 2 * (shells // 20)) * gap.width
    return 0.5 * carried * gap.of_a_particle() / (gap.copies * looks) / (across * gap.height)


def torque_of(sums, before, gap, looks):
    """The torque on a unit of height of the outer cylinder, from the sums
    of the shells added up over `looks` looks, as the collisions of a step
    left the gas and as its flight left it.

    What carries angular momentum across the gap is r v_r v_theta of the
    particles; as with the stress between two planes, what crosses a
    surface over a step is the mean of that before the collisions and
    after them. It is taken over the gap but for a twentieth at each
    cylinder, and over every layer."""
    shells = gap.layers
    edge = shells // 20
    carried = 0.0
    for layer in range(gap.along):
        for shell in range(edge, shells - edge):
            row = layer * shells + shell
            carried += 0.5 * (sums[row][9] + before[row][9])
    across = (shells - 2 * edge) * gap.width
    return carried * gap.of_a_particle() / (gap.copies * looks) / (across * gap.height)


def torque_of_a_slow_flow_that_sticks(gap, viscosity):
    """For a unit of the speed of the inner cylinder."""
    inner, outer = gap.start, gap.start + gap.length
    return 4.0 * math.pi * viscosity * inner * outer * outer / (outer * outer - inner * inner)


def torque_by_the_step(name, gap):
    """What a contestant is to give for the torque, over that of a slow
    flow that sticks: that of the equations with the gas as its step has
    it."""
    radii = (gap.start, gap.start + gap.length)
    fluid = Fluid.of(gap.gas).by_the_step(name, gap.time_step)
    between = flow_between_cylinders(fluid, radii, gap.speed, shells=gap.layers)
    return between["torque"] / (gap.speed * torque_of_a_slow_flow_that_sticks(gap, gap.gas.viscosity))


def torque_between(f, settle=400.0, time=1600.0, every=None):
    """Runs the gas between two cylinders to its steady flow and on; gives
    the torque over that of a slow flow that sticks."""
    gap, backend = f.gap, f.backend
    every = every or max(1, int(round(0.5 / gap.time_step)))
    for _ in range(int(math.ceil(settle / gap.time_step))):
        f.step()
    after = before = None
    looks = 0
    for step in range(1, max(1, int(round(time / gap.time_step))) + 1):
        if step % every == 0:
            kept = []
            f.step(between=lambda: kept.append(backend.sums()))
            before = added(before, kept[0])
            after = added(after, backend.sums())
            looks += 1
        else:
            f.step()
    torque = torque_of(after, before, gap, looks)
    return torque / (gap.speed * torque_of_a_slow_flow_that_sticks(gap, gap.gas.viscosity)), after, looks


# -------------------------------------------------------------- the vortices


def reynolds_number(fluid, radii, speed):
    """Of the flow without vortices: the speed of the gas at the inner
    cylinder times the gap over the viscosity of the gas at its mean
    temperature (test_11.rs)."""
    inner, outer = radii
    shells = 100
    between = flow_between_cylinders(fluid, radii, speed, shells=shells)
    width = (outer - inner) / shells
    weights = [between["density"][k] * (inner + (k + 0.5) * width) for k in range(shells)]
    warmth = sum(w * t for w, t in zip(weights, between["temperature"])) / sum(weights)
    at_the_wall = 1.5 * between["velocity"][0] - 0.5 * between["velocity"][1]
    return at_the_wall * (outer - inner) / (fluid.viscosity * warmth**fluid.exponent)


def critical_speed(fluid, radii, reynolds=CRITICAL_REYNOLDS_NUMBER, most=4.6):
    """The speed of the inner cylinder at which the flow of `fluid` has
    the Reynolds number given."""
    low, high = 0.05, most
    for _ in range(40):
        middle = 0.5 * (low + high)
        if reynolds_number(fluid, radii, middle) < reynolds:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


class Vortices:
    """One run of the vortices: 80 stretches of 250 mean collision times,
    and for each stretch the strength of the rings of every copy and the
    torque (test_11.rs)."""

    def __init__(self, f, time=20000.0, stretches=STRETCHES):
        self.f = f
        gap = f.gap
        self.stretch = time / stretches
        self.steps_of_a_stretch = max(1, int(round(self.stretch / gap.time_step)))
        self.every = max(1, int(round(1.0 / gap.time_step)))
        self.stretches = stretches
        self.without = gap.between["torque"]
        self.strengths = []
        self.torques = []

    def run_a_stretch(self):
        f = self.f
        gap, backend = f.gap, f.backend
        backend.forget_the_cells()
        carried = [0.0]
        looks = 0

        def look():
            carried[0] += carried_across(backend.sums_of_one(9), gap)

        for step in range(1, self.steps_of_a_stretch + 1):
            if step % self.every == 0:
                f.step(between=look)
                look()
                backend.look_at_the_cells()
                looks += 1
            else:
                f.step()
        self.strengths.append(backend.rings(gap.along, gap.layers, MODES))
        self.torques.append(torque_of_what_is_carried(carried[0], gap, looks) / self.without)

    def of_a_copy(self, copy):
        """The strength of each ring of one copy, stretch by stretch."""
        return [[stretch[copy][mode] for stretch in self.strengths] for mode in range(MODES)]


def in_the_end(strengths):
    """Of one copy, from the strength of each ring stretch by stretch: the
    ring that is strongest over the last quarter of the run, and its
    strength there."""
    end = max(1, len(strengths[0]) // 4)
    means = [sum(abs(a) for a in mode[-end:]) / end for mode in strengths]
    strongest = max(range(len(means)), key=lambda m: means[m])
    return strongest, means[strongest]


def still_growing(of_the_ring, least):
    end = max(1, len(of_the_ring) // 4)
    last = [abs(a) for a in of_the_ring[-end:]]
    early = sum(last[: end // 2]) / max(1, end // 2)
    late = sum(last[end // 2 :]) / max(1, end - end // 2)
    return late > least and late > 1.1 * early


def rate_of_growth(of_the_ring, strength, stretch):
    """The rate at which a ring grows, from a tenth of its strength in the
    end to a half of it."""
    sizes = [abs(a) for a in of_the_ring]
    to = next((k for k, a in enumerate(sizes) if a >= 0.5 * strength), None)
    if to is None:
        return None
    below = [k for k in range(to) if sizes[k] < 0.1 * strength]
    start = below[-1] + 1 if below else 0
    if to < start + 3:
        return None
    ks = range(start, to)
    return slope([(k + 0.5) * stretch for k in ks], [math.log(sizes[k]) for k in ks])


def critical_speed_of_the_runs(speeds, strengths, least):
    """The speed at which the square of the strength of the rings goes to
    nothing, from the speeds at which there are rings."""
    kept = [(u, a * a) for u, a in zip(speeds, strengths) if a > least]
    if len(kept) < 2:
        return None
    rise = slope([u for u, _ in kept], [y for _, y in kept])
    if rise <= 0.0:
        return None
    return sum(u for u, _ in kept) / len(kept) - sum(y for _, y in kept) / len(kept) / rise


# --------------------------------------------------------------- the mixture


def law_of_the_end(a, radius):
    """The number density of a gas that turns with the cylinder as one
    body, at a radius over that of the cylinder, over its mean: `a` is
    m U^2 / 2 T."""
    if abs(a) < 1e-6:
        return 1.0
    return a * math.exp(a * (radius * radius - 1.0)) / (1.0 - math.exp(-a))


def law_of_a_ring(a, low, high):
    """The mean of that over a ring."""
    if abs(a) < 1e-6:
        return 1.0
    return (math.exp(a * (high * high - 1.0)) - math.exp(a * (low * low - 1.0))) / ((high * high - low * low) * (1.0 - math.exp(-a)))


def mean_square_radius_in_the_end(a):
    if abs(a) < 1e-6:
        return 0.5
    return 1.0 / (1.0 - math.exp(-a)) - 1.0 / a


def of_the_mixture(sums, gap):
    """From the sums of the shells of a mixture in a cylinder: how far it
    turns with the wall, and how far the argon has gone to the wall of
    what it is to go in the end."""
    masses = gap.gas.masses
    radius = gap.start + gap.length
    speed = gap.speed
    n = [sum(row[0] for row in sums[kind::2]) for kind in (0, 1)]
    momentum = [sum(row[8] for row in sums[kind::2]) for kind in (0, 1)]
    squares = [sum(row[10] for row in sums[kind::2]) for kind in (0, 1)]
    turned = sum(m * p for m, p in zip(masses, momentum)) / (sum(m * s for m, s in zip(masses, squares)) * speed / radius)
    in_the_end = [mean_square_radius_in_the_end(m * speed * speed / 2.0) for m in masses]
    apart = (squares[0] / n[0] - squares[1] / n[1]) / (radius * radius * (in_the_end[0] - in_the_end[1]))
    return turned, apart


def time_taken(times, shares):
    """The time that something takes to come to one: the area between it
    and one."""
    return sum((times[i + 1] - times[i]) * (1.0 - 0.5 * (shares[i] + shares[i + 1])) for i in range(len(times) - 1))


def spun_up(f, time=800.0, looks=80):
    """Runs the mixture; gives the time of its spin-up, the time in which
    its gases come apart, and over the last tenth of the run the number
    density of each gas in rings of four shells with what the law of the
    end gives there."""
    gap, backend = f.gap, f.backend
    steps = max(int(round(time / gap.time_step)), looks)
    times, turned, apart = [], [], []
    last = max(1, int(round(0.1 * steps)))
    end = None
    look = 0
    for step in range(0, steps + 1):
        if step:
            f.step()
        sums = None
        if step * looks >= look * steps:
            sums = backend.sums()
            a, b = of_the_mixture(sums, gap)
            times.append(step * gap.time_step)
            turned.append(a)
            apart.append(b)
            look += 1
        if step > steps - last and step % 4 == 0:
            end = added(end, sums or backend.sums())
    rings = []
    shells = gap.layers
    each = 4
    samples = sum(row[0] for row in end) / gap.particles
    for begins in range(0, shells, each):
        low, high = begins / shells, min(shells, begins + each) / shells
        found = []
        law = []
        for kind in (0, 1):
            held = sum(end[2 * shell + kind][0] for shell in range(begins, min(shells, begins + each)))
            of_the_kind = sum(row[0] for row in end[kind::2])
            found.append(held / of_the_kind / (high * high - low * low))
            law.append(law_of_a_ring(gap.gas.masses[kind] * gap.speed**2 / 2.0, low, high))
        rings.append((0.5 * (low + high) * (gap.start + gap.length), found, law))
    return {
        "spin_up": time_taken(times, turned), "separation": time_taken(times, apart), "rings": rings,
        "turned": turned, "apart": apart, "times": times, "looks_at_the_end": samples,
    }
