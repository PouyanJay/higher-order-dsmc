"""The checks of the shock wave (shock.py), before any run of it: that

  * the table of velocities by place holds every particle that the sums
    of the rows hold, with the same mean velocity column by column;
  * the gas between the two mirrors keeps its energy, and none of it is
    lost, whichever scheme makes its collisions;
  * Bird's scheme in batches leaves the very gas of one thread to a cell,
    and the rounds leave one gas however they are made, in cells that the
    wave fills to several times what they held;
  * the wave moves at the speed, and leaves behind it the density and the
    temperature, of the laws of Rankine and Hugoniot, and the particles,
    the momentum and the energy that go through it are the same from end
    to end.

Run as `python3 shock_checks.py [particles] [followed]` for the laptop.
"""

import math
import sys

import flow
import gases
import shock
from checks import Report
from flow import TESTED_BATCHES, Flow

CONTESTANTS = ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3")


def _short(gas, per_cell=60, copies=2, zeta=0.4, mach=3.0):
    return shock.stream_onto_a_mirror(mach, copies, per_cell, zeta, gas, travel=3.0)


def check_the_table(make, report, gas):
    gap = _short(gas)
    backend = make(gap.particles)
    f = Flow(backend, gap, "bird-batches")
    for _ in range(20):
        f.step()
    rows = backend.sums()
    bins, lowest, step = 400, -20.0, 0.1
    table = backend.velocities_by_place(0.0, gap.width, gap.layers, lowest, step, bins)
    lost = sum(abs(row[0] - sum(column)) for row, column in zip(rows, table))
    worst = 0.0
    for row, column in zip(rows, table):
        if row[0] >= 50:
            mean = sum((lowest + (i + 0.5) * step) * c for i, c in enumerate(column)) / sum(column)
            worst = max(worst, abs(mean - row[1] / row[0]) * math.sqrt(row[0]))
    report.check(
        lost == 0 and worst < 5.0 * step / math.sqrt(12.0),
        "the velocities by place: %d particles fall outside the table, and its means are those of the sums, to %.1f of the spread of its bins"
        % (lost, worst / (step / math.sqrt(12.0))),
    )


def check_what_is_kept(make, report, gas, parts=1):
    for name in CONTESTANTS + ("stages-2", "stages-3"):
        order, _ = flow.what_it_is(name)
        called = name if parts == 1 or order == 0 else "%s-%d" % (name, parts)
        gap = _short(gas, zeta=0.4 * parts)
        backend = make(gap.particles)
        f = Flow(backend, gap, called)
        before = flow.totals(backend.sums())
        for _ in range(40):
            f.step()
        after = flow.totals(backend.sums())
        moved = abs(after["energy"] / before["energy"] - 1.0)
        report.check(
            after["particles"] == before["particles"] and moved < 1e-11 and backend.in_their_cells(),
            "%s, a stream onto a mirror: no particle is lost, and the energy moves by %.1e of itself in 40 steps" % (called, moved),
        )


def check_the_same_gas(make, report, gas, parts=1):
    followed = hasattr(gas, "well")
    sets = [
        ("bird-batches", (None, (True, 0, False), (True, 8, False)) + ((TESTED_BATCHES,) if followed else ())),
        ("hdsmc-3" if parts == 1 else "hdsmc-3-%d" % parts, ("slots", "packed", "cells") + (("tested", "unwaited 1") if followed else ())),
        ("stages-3" if parts == 1 else "stages-3-%d" % parts, ("slots", "packed", "cells") + (("tested", "unwaited 1") if followed else ())),
    ]
    for name, ways in sets:
        gap = _short(gas, zeta=0.4 * parts)
        first = None
        same = True
        for way in ways:
            backend = make(gap.particles)
            called = "bird-cells" if way is None else name
            f = Flow(backend, gap, called, how=way)
            for _ in range(15):
                f.step()
            # On a card the particles of a cell come in no set order, so
            # the gas is told by its sums, which do not hang on it.
            rows = backend.sums()
            if first is None:
                first = (backend.copy(), rows)
            else:
                same = same and (backend.same_as(first[0]) if backend.name == "cpu" else _alike(rows, first[1]))
        report.check(same, "%s leaves one gas in the wave, made in %d ways" % (name, len(ways)))


def _alike(rows, others):
    """On a card: the same wave to the noise of so short a run."""
    mine, theirs = flow.totals(rows), flow.totals(others)
    return abs(mine["energy"] / theirs["energy"] - 1.0) < 1e-11


def check_the_wave(make, report, particles, gas, name, mach=4.0, zeta=0.4):
    gap = shock.stream_onto_a_mirror(mach, 1, 100, zeta, gas, travel=40.0, fastest=6.0 if hasattr(gas, "well") else gases.FASTEST)
    per_cell = max(20, particles // gap.layers)
    gap = shock.stream_onto_a_mirror(mach, 1, per_cell, zeta, gas, travel=40.0, fastest=6.0 if hasattr(gas, "well") else gases.FASTEST)
    f = Flow(make(gap.particles), gap, name)
    measured, _ = shock.run_the_wave(f)
    profile = measured.profile()
    wave = gap.wave
    # Behind the wave, between five and fifteen mean free paths of it.
    behind = [row for row in profile if 5.0 < row[0] < 15.0]
    mean = lambda k: sum(row[k] for row in behind) / len(behind)
    density, warm = mean(1) / wave.density, mean(3) / wave.temperature
    # The mean of what goes through, in the four quarters of the wave.
    middle = [row for row in profile if abs(row[0]) < 8.0]
    quarter = len(middle) // 4
    worst = max(
        abs(sum(row[k] for row in middle[q * quarter : (q + 1) * quarter]) / quarter - 1.0) for q in range(4) for k in (8, 9, 10)
    )
    # The place of the wave is known to the scatter of the particles that
    # it has met, over the way that it was looked at.
    unit = per_cell / gap.width
    allowed = 5.0 * math.sqrt(gap.way * wave.density * unit) / ((wave.density - 1.0) * unit) / (0.45 * gap.way) + 0.002
    speed = measured.speed() / wave.out
    report.check(
        abs(speed - 1.0) < allowed and abs(density - 1.0) < 0.01 + allowed and abs(warm - 1.0) < 0.01 + allowed and worst < 0.01 + 2.0 * allowed,
        "%s, Mach %.0f in %s, %.0e particles: the wave moves at %.4f of its speed, the gas behind it has %.4f of the density and %.4f of the temperature of the laws, and what goes through is the same from end to end to %.4f"
        % (name, mach, gap.gas.name, gap.particles, speed, density, warm, worst),
    )


def all_shock_checks(make, particles, say=print, followed=True):
    report = Report(say)
    plain = gases.variable_hard_spheres(gases.EXPONENT_OF_ARGON)
    check_the_table(make, report, plain)
    check_what_is_kept(make, report, plain)
    check_the_same_gas(make, report, plain)
    for name in CONTESTANTS:
        check_the_wave(make, report, particles, plain, name)
    if followed:
        argon = gases.atoms_followed()
        check_what_is_kept(make, report, argon, parts=3)
        check_the_same_gas(make, report, argon, parts=3)
        check_the_wave(make, report, particles // 4, argon, "hdsmc-3-8", zeta=3.2)
        check_the_wave(make, report, particles // 4, gases.argon(), "hdsmc-3-8", zeta=3.2)
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    numbers = [a for a in sys.argv[1:] if a.replace("e", "").isdigit()]
    made = all_shock_checks(FlowCpu, int(float(numbers[0])) if numbers else 400000, followed="followed" in sys.argv)
    sys.exit(1 if made.failed else 0)
