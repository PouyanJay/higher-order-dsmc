"""A shock wave, made as a shock tube makes it: a stream of gas runs onto
a mirror, and the wave travels back through the stream.

The mirror is at the place nothing, and the gas comes at it from above.
No particle is put in or taken out, so every copy of the flow keeps its
number, and the place of the wave cannot wander: where the wave is follows
from how many particles have been stopped. The far end of the stream runs
away from the upper end of the gap and leaves nothing behind it; the gap
is made long enough that the hole it leaves never meets the wave.

The units are those of the other flows, with the gas ahead of the wave at
the temperature and the number density one. What is measured is given in
the frame of the wave and the other way about, as it is always drawn: the
cold gas comes from the left, and the place nothing is where the number
density is half way between its two ends.

The mean free path that thicknesses are given in is that of the gas ahead
of the wave by its viscosity, 16 / (5 sqrt(2 pi)) mu / (rho sqrt(R T)),
which is the one that Alsmeyer's measurements are given in.
"""

import math

import flow
import gases
from flow import SPECULAR, STREAMING, Gap

HEAT_RATIO = 5.0 / 3.0
# The far end of the stream runs into nothing: this many thermal speeds
# ahead of the stream is as fast as the hole that it leaves is let grow.
OF_THE_HOLE = 4.5


class Wave:
    """The two ends of a shock wave of a Mach number, by the laws of
    Rankine and Hugoniot: for a gas of atoms, or with another ratio of the
    heats for molecules that turn (7 to 5 for rods)."""

    def __init__(self, mach, heat_ratio=HEAT_RATIO):
        g = heat_ratio
        m2 = mach * mach
        self.mach = mach
        self.heat_ratio = g
        self.density = (g + 1.0) * m2 / ((g - 1.0) * m2 + 2.0)
        self.pressure = 1.0 + 2.0 * g / (g + 1.0) * (m2 - 1.0)
        self.temperature = self.pressure / self.density
        # The speed of the gas into the wave and out of it.
        self.into = mach * math.sqrt(g)
        self.out = self.into / self.density
        # The stream runs at the mirror with the difference, and the wave
        # comes back with the speed at which the gas leaves it.
        self.stream = self.into - self.out

    def fluxes(self):
        """The particles, the momentum and the energy that go through."""
        u = self.into
        g = self.heat_ratio
        return u, u * u + 1.0, 0.5 * u * (u * u + 2.0 * g / (g - 1.0))


def mean_free_path(gas):
    """Of the gas ahead of the wave, by its viscosity."""
    return 16.0 / (5.0 * math.sqrt(2.0 * math.pi)) * gas.viscosity


def stream_onto_a_mirror(mach, copies, per_cell, zeta, gas=None, travel=45.0, width=0.25, fastest=gases.FASTEST):
    """The flow, long enough for the wave to travel `travel` mean free
    paths. `zeta` is the collision fraction of a step in the gas behind
    the wave, where it is largest, and `per_cell` the particles of a cell
    ahead of it. `fastest` is the relative speed that the pairs are
    counted for, in thermal speeds of the gas behind the wave."""
    gas = gas or gases.variable_hard_spheres(gases.EXPONENT_OF_ARGON)
    wave = Wave(mach, getattr(gas, "heat_ratio", HEAT_RATIO))
    # In the wave of a gas of molecules that turn, the flight is for a
    # while as hot as behind the wave of a gas of atoms: the turning has
    # not yet taken its share. The pairs are counted for that.
    hot = max(wave.temperature, Wave(mach).temperature)
    way = travel * mean_free_path(gas)
    time = way / wave.out
    length = (wave.into + OF_THE_HOLE) * time + 10.0
    layers = int(math.ceil(length / width))
    gap = Gap(
        "a stream onto a mirror", layers * width, layers, copies, per_cell, zeta, (SPECULAR, 0.0, 1.0),
        (SPECULAR, 0.0, 1.0), STREAMING, -wave.stream, gas=gas,
        hottest=hot * (fastest / gases.FASTEST) ** 2, densest=wave.density,
    )
    gap.wave = wave
    gap.way = way
    gap.time = time
    return gap


def middle_of_the_wave(rows, gap):
    """Where the number density is half way between its two ends: the
    straight line that fits the place against the density over the cells
    of the wave that are between 0.3 and 0.7 of the way up."""
    per = gap.per_cell * gap.copies
    high = gap.wave.density
    share = [(row[0] / per - 1.0) / (high - 1.0) for row in rows]
    # From the far end of the stream down: the first stretch of three
    # cells together that is over the middle.
    layer = gap.layers - 2
    while layer > 1 and (share[layer - 1] + share[layer] + share[layer + 1]) / 3.0 < 0.5:
        layer -= 1
    low = layer
    while low > 0 and sum(share[max(0, low - 1) : low + 2]) / len(share[max(0, low - 1) : low + 2]) < 0.7:
        low -= 1
    top = layer
    while top < gap.layers - 1 and sum(share[top - 1 : top + 2]) / 3.0 > 0.3:
        top += 1
    inside = range(low, top + 1)
    if len(inside) < 3:
        return gap.centre(layer)
    places = [gap.centre(l) for l in inside]
    values = [share[l] for l in inside]
    against = flow.slope(places, values)
    if against >= 0.0:
        return gap.centre(layer)
    return sum(places) / len(places) + (0.5 - sum(values) / len(values)) / against


class Measured:
    """What is added up in the frame of the wave: the sums of the rows of
    flow_kernels.h in columns of the width of a cell from `half` behind
    the wave to `half` ahead of it, as the flight of a step left the gas
    and as its collisions left it, and the velocities along x and across
    it by place. A cell lies over two columns, and is shared between
    them. In a gas of molecules that turn, the energy of the turning and
    what of it is carried along x are added up too (flow_kernels.h)."""

    SUMS = 8

    def __init__(self, gap, half, bins=160, columns=160):
        self.gap = gap
        self.half = half
        self.turns = getattr(gap.gas, "turns", False)
        if self.turns:
            self.SUMS = 11
        self.columns = 2 * int(math.ceil(half / gap.width))
        self.sums = [[0.0] * self.SUMS for _ in range(self.columns)]
        self.before = [[0.0] * self.SUMS for _ in range(self.columns)]
        self.weight = [0.0] * self.columns
        self.looks = []
        self.across = columns
        self.bins = bins
        hot = math.sqrt(gap.wave.temperature)
        self.lowest = -gap.wave.stream - 5.0
        self.highest = max(5.0, 5.0 * hot)
        self.step = (self.highest - self.lowest) / bins
        self.along = self.sideways = None
        self.side_step = 10.0 * hot / bins

    def look(self, time, before, after, backend):
        gap = self.gap
        centre = middle_of_the_wave(after, gap)
        self.looks.append((time, centre))
        begins = centre - 0.5 * self.columns * gap.width
        first = int(math.floor(begins / gap.width))
        share = begins / gap.width - first
        for layer in range(max(0, first), min(gap.layers, first + self.columns + 1)):
            column = layer - first
            for at, weight in ((column - 1, share), (column, 1.0 - share)):
                if 0 <= at < self.columns and weight > 0.0:
                    self.weight[at] += weight
                    for m in range(self.SUMS):
                        self.sums[at][m] += weight * after[layer][m]
                        self.before[at][m] += weight * before[layer][m]
        wide = self.columns * gap.width / self.across
        along = backend.velocities_by_place(begins, wide, self.across, self.lowest, self.step, self.bins, 0)
        sideways = backend.velocities_by_place(begins, wide, self.across, -0.5 * self.bins * self.side_step, self.side_step, self.bins, 1)
        if self.along is None:
            self.along, self.sideways = along, sideways
        else:
            for mine, more in ((self.along, along), (self.sideways, sideways)):
                for row, other in zip(mine, more):
                    for i, count in enumerate(other):
                        row[i] += count

    def speed(self):
        """Of the wave, from where it was at each look."""
        return flow.slope([t for t, _ in self.looks], [x for _, x in self.looks])

    def profile(self):
        """Column by column in the frame of the wave, from the cold gas to
        the hot: the place in mean free paths, the number density, the
        velocity, the temperature, that along the flow and that across it,
        the stress and the heat flux along the flow, and the particles,
        the momentum and the energy that go through, each over what goes
        through the cold gas. The temperature is that of the flight; in a
        gas of molecules that turn the temperature of the turning comes
        last, and the energy that goes through has that of the turning
        in it."""
        gap = self.gap
        per = gap.per_cell * gap.copies
        path = mean_free_path(gap.gas)
        speed = self.speed()
        into = gap.wave.fluxes()
        out = []
        for column in reversed(range(self.columns)):
            if self.weight[column] <= 0.0 or self.sums[column][0] <= 0.0:
                continue
            def moments(s):
                n = s[0]
                v = s[1] / n
                xx = s[4] / n - v * v
                rest = s[5] / n
                # The third moments about the mean velocity, and the
                # energy that goes through in the frame of the wave.
                heat = s[7] / n - 3.0 * v * s[4] / n - v * rest + 2.0 * v**3
                w = speed
                through = s[7] / n - w * (3.0 * s[4] / n + rest) + 3.0 * w * w * v - w**3
                turning = 0.0
                if self.turns:
                    # Twice the energy of the turning that is carried
                    # through, and its temperature: a rod turns two ways.
                    through += 2.0 * (s[9] / n - w * s[10] / n)
                    turning = s[10] / n
                return n, v, xx, 0.5 * (rest - (s[2] / n) ** 2 - (s[3] / n) ** 2), heat, through, turning
            a, b = moments(self.sums[column]), moments(self.before[column])
            n = a[0] / self.weight[column] / per
            v = speed - a[1]
            along, across = 0.5 * (a[2] + b[2]), 0.5 * (a[3] + b[3])
            warm = (along + 2.0 * across) / 3.0
            place = -(column + 0.5 - 0.5 * self.columns) * gap.width / path
            row = (
                place, n, v, warm, along, across, n * (along - warm), -0.25 * n * (a[4] + b[4]),
                n * v / into[0], n * (v * v + along) / into[1], -0.25 * n * (a[5] + b[5]) / into[2],
            )
            out.append(row + (0.5 * (a[6] + b[6]),) if self.turns else row)
        return out


PROFILE = (
    "place", "density", "velocity", "temperature", "temperature_along", "temperature_across", "stress", "heat_flux",
    "particles_through", "momentum_through", "energy_through",
)
# What a gas of molecules that turn has after those.
PROFILE_OF_THE_TURNING = ("temperature_of_the_turning",)


def _fitted(xs, ys, degree):
    """The polynomial that fits best, by its coefficients from the
    constant up: the normal equations, with the middle at nothing."""
    n = degree + 1
    rows = [[sum(x ** (i + j) for x in xs) for j in range(n)] + [sum(y * x**i for x, y in zip(xs, ys))] for i in range(n)]
    for i in range(n):
        lead = max(range(i, n), key=lambda r: abs(rows[r][i]))
        rows[i], rows[lead] = rows[lead], rows[i]
        for r in range(i + 1, n):
            by = rows[r][i] / rows[i][i]
            for c in range(i, n + 1):
                rows[r][c] -= by * rows[i][c]
    out = [0.0] * n
    for i in reversed(range(n)):
        out[i] = (rows[i][n] - sum(rows[i][j] * out[j] for j in range(i + 1, n))) / rows[i][i]
    return out


def shape_of_the_wave(profile, wave):
    """What an experiment gives of a wave: its thickness by the steepest
    place of the number density, in mean free paths; how much of it lies
    ahead of its middle against behind (the asymmetry Q of Schmidt and
    Alsmeyer); and beside them how far the temperature runs ahead of the
    density, and the highest of the temperature and of that along the
    flow over the temperature behind the wave."""
    places = [row[0] for row in profile]
    share = [(row[1] - 1.0) / (wave.density - 1.0) for row in profile]
    warm = [(row[3] - 1.0) / (wave.temperature - 1.0) for row in profile]
    turns = len(profile[0]) > len(PROFILE)
    thickness = 4.0
    for _ in range(20):
        # A cubic through the part of the wave about its middle.
        half = 0.3 * thickness
        inside = [i for i, x in enumerate(places) if abs(x) <= half]
        if len(inside) < 6:
            half = 4.0 * abs(places[1] - places[0])
            inside = [i for i, x in enumerate(places) if abs(x) <= half]
        c = _fitted([places[i] for i in inside], [share[i] for i in inside], 3)
        steepest = max(c[1] + 2.0 * c[2] * x + 3.0 * c[3] * x * x for x in [half * k / 50.0 for k in range(-50, 51)])
        now = 1.0 / steepest
        if abs(now - thickness) < 1e-7:
            break
        thickness = now
    middle = _crossing(places, share, 0.5, thickness)
    step = places[1] - places[0]
    ahead = sum(s for x, s in zip(places, share) if x < middle) * step
    behind = sum(1.0 - s for x, s in zip(places, share) if x > middle) * step
    out = {
        "thickness": thickness, "path_over_thickness": 1.0 / thickness, "asymmetry": ahead / behind,
        "temperature_ahead_by": middle - _crossing(places, warm, 0.5, thickness),
        "highest_temperature": _highest([row[3] for row in profile]) / wave.temperature,
        "highest_temperature_along": _highest([row[4] for row in profile]) / wave.temperature,
    }
    if turns:
        # How far the temperature of the turning lags behind the number
        # density, in mean free paths: what Robben and Talbot measured.
        turning = [(row[11] - 1.0) / (wave.temperature - 1.0) for row in profile]
        out["turning_behind_by"] = _crossing(places, turning, 0.5, thickness) - middle
    return out


def _crossing(places, values, level, thickness):
    """Where the values go through the level, from a straight line through
    those about it."""
    i = next(k for k in range(1, len(values) - 1) if sum(values[k - 1 : k + 2]) / 3.0 >= level)
    half = 0.12 * thickness
    inside = [k for k in range(len(values)) if abs(places[k] - places[i]) <= half]
    if len(inside) < 3:
        inside = [i - 1, i, i + 1]
    xs, ys = [places[k] for k in inside], [values[k] for k in inside]
    return sum(xs) / len(xs) + (level - sum(ys) / len(ys)) / flow.slope(xs, ys)


def _highest(values):
    return max(sum(values[k - 1 : k + 2]) / 3.0 for k in range(1, len(values) - 1))


def run_the_wave(f, settle=0.55, looks=40, half=None, drawn=60, clock=None, again=None, again_at=(0.1, 0.5), tell=None):
    """Takes the flow to its end. The wave is looked at `looks` times over
    the part of its way after `settle` of it; over the whole of its way
    the density and the temperature of the whole gap are kept at `drawn`
    times, for a picture of the wave leaving the mirror. `clock`, where
    it is given, is told when a step begins and when it ends, and whether
    it was looked at. `again`, where it is given, is called at the parts
    `again_at` of the way, to choose anew how the collisions are made: it
    may take some steps of the flow. `tell`, where it is given, is told
    twenty times how many of the steps are made."""
    gap, backend = f.gap, f.backend
    steps = int(math.ceil(gap.time / gap.time_step))
    first = int(settle * steps)
    every = max(1, (steps - first) // looks)
    half = half or min(20.0 * mean_free_path(gap.gas), 0.45 * settle * gap.way)
    measured = Measured(gap, half)
    per = gap.per_cell * gap.copies
    course = []
    shown = max(1, steps // drawn)
    kept = {}
    left = [int(part * steps) for part in again_at] if again else []
    while f.steps < steps:
        if left and f.steps >= left[0]:
            left.pop(0)
            again()
        step = f.steps + 1
        looked = step > first and (step - first) % every == 0
        if clock:
            clock(True)
        if looked:
            f.step(between=lambda: kept.__setitem__("before", backend.sums()))
        else:
            f.step()
        if clock:
            clock(False, looked)
        if looked:
            measured.look(step * gap.time_step, kept["before"], backend.sums(), backend)
        if tell and step % max(1, steps // 20) == 0:
            tell(step, steps)
        if step % shown == 0:
            rows = backend.sums()
            course.append((step * gap.time_step, [
                (row[0] / per, (row[4] + row[5] - (row[1] ** 2 + row[2] ** 2 + row[3] ** 2) / row[0]) / row[0] / 3.0 if row[0] > 1 else 0.0)
                for row in rows
            ]))
    return measured, course


def drawn_small(course, gap, columns=400):
    """The course of the wave in fewer columns, for a file."""
    each = max(1, gap.layers // columns)
    return {
        "width": each * gap.width / mean_free_path(gap.gas), "times": [t for t, _ in course],
        "density": [[round(sum(n for n, _ in rows[l : l + each]) / each, 4) for l in range(0, gap.layers - each + 1, each)] for _, rows in course],
        "temperature": [[
            round(sum(n * w for n, w in rows[l : l + each]) / max(sum(n for n, _ in rows[l : l + each]), 1e-9), 4)
            for l in range(0, gap.layers - each + 1, each)] for _, rows in course],
    }


if __name__ == "__main__":
    import sys
    import time

    from flow_backends import FlowCpu

    mach = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    names = sys.argv[2].split(",") if len(sys.argv) > 2 else ["bird-batches"]
    per_cell = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    zeta = float(sys.argv[4]) if len(sys.argv) > 4 else 0.4
    gas = gases.GASES[sys.argv[5]]() if len(sys.argv) > 5 else None
    for name in names:
        gap = stream_onto_a_mirror(mach, 1, per_cell, zeta, gas)
        began = time.time()
        f = flow.Flow(FlowCpu(gap.particles), gap, name)
        measured, course = run_the_wave(f)
        profile = measured.profile()
        shape = shape_of_the_wave(profile, gap.wave)
        ends = [profile[k][1:4] for k in (2, -3)]
        through = [max(abs(row[k] - 1.0) for row in profile) for k in (8, 9, 10)]
        print("Mach %.2f %s: N %d, %d layers, step %.4f, %d steps, %.0f s" % (
            mach, name, gap.particles, gap.layers, gap.time_step, f.steps, time.time() - began))
        print("  the speed of the wave %.4f (%.4f); density %.4f (%.4f), temperature %.4f (%.4f) behind it; through it to %s" % (
            measured.speed(), gap.wave.out, ends[1][0], gap.wave.density, ends[1][2], gap.wave.temperature,
            ", ".join("%.3f" % t for t in through)))
        print("  " + ", ".join("%s %.4f" % item for item in shape.items()), f.counted())
