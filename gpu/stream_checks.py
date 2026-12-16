"""Checks of a stream past a cylinder (stream.py).

  * every particle of the stream lies in the stretch of its cell, the
    cells fill the half circle, and the store holds the rest;
  * a gas at rest with a cylinder of its own temperature stays as it is:
    as dense and as warm in front, behind and at the wall, whose pressure
    is the gas's and which takes no heat, with each scheme;
  * without collisions the wall is given the pressure, the friction and
    the heat that theory gives a stream that no molecule returns to, to
    each place of it and in all;
  * the collisions keep the momentum and the energy, and every way of
    making them leaves the same gas, bit for bit;
  * (long) the drag and the heat of the published flow.

Run as a file they go over the laptop's kernels: python3 stream_checks.py
[particles].
"""

import math
import sys

import flow
import gases
import stream
from checks import Report

WAYS = ("slots", "packed", "cells")


def small_stream(particles, speed=12.0, wall=2.5, **more):
    how = dict(across=40, along=36, front=2.5, rear=3.5, stretch=2.0, time_step=0.02)
    how.update(more)
    return stream.Stream("a small stream", 4.0, speed, wall, particles, gas=gases.variable_hard_spheres(0.734), **how)


def check_the_cells(make, report, particles):
    s = small_stream(particles)
    volume = sum(s.volumes())
    half = 0.5 * math.pi * (s.circle**2 - s.start**2)
    backend = make(s.particles)
    f = flow.Flow(backend, s, "hdsmc-3-4")
    for _ in range(40):
        f.step()
    wrong = outside = 0
    starts = [int(x) for x in backend.starts]
    inside = backend.inside()
    asked = range(0, s.particles, max(1, s.particles // 4000))
    cell = 0
    for i in asked:
        x, y, _ = backend.one_particle(i)
        far = math.hypot(x - s.centre, y)
        if i >= inside:
            outside += far >= s.circle * (1 - 1e-12)
            continue
        while starts[cell + 1] <= i:
            cell += 1
        column, row = divmod(cell, s.layers)
        share = (math.hypot(x, y) - s.start) / s.ray(math.atan2(y, x))
        angle = math.atan2(y, x) / math.pi * s.along
        if not (s.edge(row) - 1e-9 <= share <= s.edge(row + 1) + 1e-9 and column - 1e-9 <= angle <= column + 1 + 1e-9 and y >= 0.0):
            wrong += 1
    in_the_store = sum(1 for i in asked if i >= inside)
    report.check(
        abs(volume / half - 1.0) < 1e-9 and wrong == 0 and outside == in_the_store and sum(int(c) for c in backend.count[: s.cells + 1]) == s.particles,
        "a stream past a cylinder: its cells fill the half circle to %.0e, %d particles asked lie in their cells (%d do not), and those of the store are outside the circle (%d of %d)"
        % (abs(volume / half - 1.0), len(asked), wrong, outside, in_the_store),
    )


def check_the_gas_at_rest(make, report, particles, name):
    s = small_stream(particles, speed=0.0, wall=1.0, time_step=0.1, hottest=1.0, fastest=8.0, room=1.3)
    f = flow.Flow(make(s.particles), s, name, seed=5)
    at_the_start = f.backend.inside()
    done = stream.follow(f, 100, 500)
    rows = done.along_the_wall()
    pressure = sum(r[1] for r in rows) / len(rows)
    friction = sum(r[2] for r in rows) / len(rows)
    heat = sum(r[3] for r in rows) / len(rows)
    met = sum(row[0] for row in done.wall)
    scatter = 1.0 / math.sqrt(met)
    parts = {"in front": [], "behind": [], "by the wall": []}
    for cell, row in enumerate(done.cells):
        column, of_the_ray = divmod(cell, s.layers)
        parts["by the wall" if of_the_ray < 4 else ("in front" if column >= s.along // 2 else "behind")].append(cell)
    worst, said = 0.0, []
    for part, cells in parts.items():
        n = sum(done.cells[c][0] for c in cells)
        volume = sum(1.0 / s.rooms[c] for c in cells)
        density = n / (done.looks * s.per_cell * volume)
        warm = sum(done.cells[c][4] + done.cells[c][5] + done.cells[c][6] for c in cells) / n / 3.0
        worst = max(worst, abs(density - 1.0), abs(warm - 1.0))
        said.append("%s %.4f and %.4f" % (part, density, warm))
    # A particle stays for many steps, so what is added up over them is
    # worth some tens of looks.
    allowed = 4.0 / math.sqrt(particles * 10.0) * 3.0
    report.check(
        worst < allowed and abs(pressure - 1.0) < 8.0 * scatter and abs(friction) < 5.0 * scatter and abs(heat) < 8.0 * scatter
        and abs(f.backend.inside() / at_the_start - 1.0) < 6.0 / math.sqrt(particles),
        "a gas at rest about a cylinder of its own temperature, %s: the density and the temperature are %s; the wall is given the pressure %.4f, the friction %+.4f and the heat %+.4f (%d met it); %d particles at the start and %d at the end"
        % (name, ", ".join(said), pressure, friction, heat, met, at_the_start, f.backend.inside()),
    )


def of_free_molecules(speed, wall, degrees):
    """The pressure, the friction and the heat of a place of the wall at
    an angle from the front, where the molecules of a stream meet it and no
    other, and leave it with its temperature."""
    angle = math.radians(degrees)
    s = speed * math.cos(angle) / math.sqrt(2.0)
    gone = math.exp(-s * s)
    more = math.sqrt(math.pi) * s * (1.0 + math.erf(s))
    number = (gone + more) / math.sqrt(2.0 * math.pi)
    pressure = s * gone / math.sqrt(math.pi) + (0.5 + s * s) * (1.0 + math.erf(s)) + number * math.sqrt(0.5 * math.pi * wall)
    friction = number * speed * math.sin(angle)
    heat = number * (0.5 * speed * speed + 2.5 - 0.5 * gone / max(gone + more, 1e-300) - 2.0 * wall)
    return pressure, friction, heat


def check_free_molecules(make, report, particles, speed=5.0, wall=2.0):
    s = small_stream(particles, speed=speed, wall=wall, time_step=0.04)
    s.fraction = 0.0
    f = flow.Flow(make(s.particles), s, "bird-cells", seed=6)
    done = stream.follow(f, 250, 600)
    made = f.counted()["collisions"]
    off, worst = [0.0, 0.0, 0.0], 0.0
    drag = 0.0
    rows = done.along_the_wall()
    turn = math.pi / s.along
    met = [row[0] for row in done.wall][::-1]
    biggest = [0.0, 0.0, 0.0]
    for (degrees, *found), n in zip(rows, met):
        theory = [0.0, 0.0, 0.0]
        for p, w in stream.points_of_gauss(6):
            at = of_free_molecules(speed, wall, degrees + (p - 0.5) * 180.0 / s.along)
            theory = [a + w * b for a, b in zip(theory, at)]
            angle = math.radians(degrees + (p - 0.5) * 180.0 / s.along)
            drag += 2.0 * w * turn * s.start * (at[0] * math.cos(angle) + at[1] * math.sin(angle))
        for k in range(3):
            biggest[k] = max(biggest[k], abs(theory[k]))
            off[k] = max(off[k], abs(found[k] - theory[k]))
        if n > 100:
            worst = max(worst, abs(found[0] / theory[0] - 1.0) * math.sqrt(n))
    off = [a / b for a, b in zip(off, biggest)]
    total = sum(met)
    report.check(
        made == 0 and abs(done.drag() / drag - 1.0) < 5.0 / math.sqrt(total) and worst < 5.0 and max(off) < 6.0 / math.sqrt(max(met)) + 0.002,
        "a stream of free molecules at the speed %.0f: the drag of the cylinder is %.4f of the theory's; the pressure, the friction and the heat along its wall are the theory's to %.1f%%, %.1f%% and %.1f%% of the largest of each (%d met it)"
        % (speed, done.drag() / drag, 100.0 * off[0], 100.0 * off[1], 100.0 * off[2], total),
    )


def check_the_same_gas(make, report, particles):
    s = small_stream(particles, speed=12.858, time_step=0.04)
    for name in ("nanbu-6", "hdsmc-2-8", "hdsmc-3-12", "stages-3-8"):
        order, parts = flow.what_it_is(name)
        backend = make(s.particles)
        f = flow.Flow(backend, s, name, seed=3)
        for _ in range(60):
            f.step()
        f._fly(61, None)
        before = backend.copy()
        made, same = None, []
        for way in WAYS:
            backend.put_back(before)
            f.scheme = flow.rounds_in_a_way(backend, 1, 3, order, parts, way, s.gas)
            f.scheme.collide(61)
            if made is None:
                made = backend.copy()
                changed = backend.changed_since(before)
            same.append(backend.same_as(made))
        counted = f.counted()
        report.check(
            all(same) and changed > 0,
            "%s in the cells of a stream, which are of many sizes: by %s, the same gas bit for bit (%d particles changed; %.1e of the collisions over the longest step, %.1e not made)"
            % (name, ", ".join(WAYS), changed, counted["over_the_longest_step"] / counted["collisions"], counted["not_made"] / counted["collisions"]),
        )


def check_the_published_flow(make, report, particles, name="hdsmc-3-8", label=0.05, settle=6000, steps=6000):
    s = stream.lofthouse(label, particles)
    f = flow.Flow(make(s.particles), s, name, seed=1, how="packed" if name[0] != "b" else None)
    done = stream.follow(f, settle, steps)
    _, drag, heat = stream.PUBLISHED[label]
    found, front = done.drag() * s.units.force, done.heat_at_the_front() * s.units.heat
    report.check(
        abs(found / drag - 1.0) < 0.02 and abs(front / heat - 1.0) < 0.04,
        "argon at Mach 10 past a cylinder, %s, at the density that the thesis labels %.2f: the drag is %.3f N/m against %.3f (%+.2f%%), the heat at the front %.2f kW/m2 against %.2f (%+.2f%%)"
        % (name, label, found, drag, 100.0 * (found / drag - 1.0), front / 1000.0, heat / 1000.0, 100.0 * (front / heat - 1.0)),
    )
    return done


def all_stream_checks(make, particles, say=print, long=False, particles_of_the_stream=5000000):
    report = Report(say)
    check_the_cells(make, report, particles)
    for name in ("bird-batches", "hdsmc-3"):
        check_the_gas_at_rest(make, report, particles, name)
    check_free_molecules(make, report, particles)
    check_the_same_gas(make, report, particles)
    if long:
        check_the_published_flow(make, report, particles_of_the_stream)
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    numbers = [a for a in sys.argv[1:] if a.replace("e", "").isdigit()]
    made = all_stream_checks(FlowCpu, int(float(numbers[0])) if numbers else 100000)
    sys.exit(1 if made.failed else 0)
