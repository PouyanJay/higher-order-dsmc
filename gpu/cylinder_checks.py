"""The checks of the flows between two cylinders: on whichever backend is
given, that

  * a particle that meets no wall flies in a straight line, and one
    between two mirrors keeps its speed and its angular momentum;
  * a height is brought back between the ends of the axis as it is to be;
  * after flight every particle lies in the stretch of its ring;
  * a gas at rest in a cylinder filled to its axis makes the collisions
    of its number density in rings that are not of one volume;
  * between two cylinders that turn as one body the gas turns with them,
    denser towards the outer one as the law of such a gas says;
  * the strength of a ring of vortices is found in a gas that is given
    one;
  * the torque between a turning cylinder and one at rest is that of the
    solver's Test 9, and a mixture is spun up as in its Test 12.

The rings of vortices themselves take hours on a laptop and are run on a
graphics processor (flow_experiment.py), against the solver's Test 11.

Run as `python3 cylinder_checks.py [particles] [long]` for the laptop.
"""

import math
import sys

import cylinders
import flow
import gases
from checks import Report
from flow import AT_REST, CYLINDERS, DIFFUSE, PERIODIC, SPECULAR, TURNING, Flow, Gap


def ring(copies, per_cell, zeta, inner, outer, shells, low, high, profile=AT_REST, amplitude=0.0, gas=None, height=1.0, along=1, ends=PERIODIC, averaged=0):
    return Gap(
        "a gas between two cylinders", outer - inner, shells, copies, per_cell, zeta, low, high,
        profile, amplitude, gas=gas, shape=CYLINDERS, start=inner, height=height, along=along,
        ends=ends, averaged=averaged,
    )


def check_flight_between_cylinders(make, report):
    # One particle, and no wall in its way: from the radius 3 with the
    # velocity (-1.2, 0.7, 0.4) for the time 6, as in the solver's check.
    gap = ring(1, 1, 0.3, 1.0, 10.0, 1, (SPECULAR, 0.0, 1.0), (SPECULAR, 0.0, 1.0), height=5.0, along=2, ends=PERIODIC)
    backend = make(gap.particles)
    Flow(backend, gap, "bird-cells", seed=3)
    backend.put_one_particle(0, 3.0, 1.0, [-1.2, 0.7, 0.4])
    backend.move(1, time_step=6.0)
    # The gas holds two particles, and flight may have put the other first.
    r, z, v = next(p for p in (backend.one_particle(0), backend.one_particle(1)) if p[2][2] == 0.4)
    px, py = 3.0 - 1.2 * 6.0, 0.7 * 6.0
    reached = math.hypot(px, py)
    expected = (reached, 1.0 + 0.4 * 6.0, [(-1.2 * px + 0.7 * py) / reached, 3.0 * 0.7 / reached, 0.4])
    off = max([abs(r - expected[0]), abs(z - expected[1])] + [abs(a - b) for a, b in zip(v, expected[2])])
    report.check(off < 1e-12, "a particle that meets no wall flies in a straight line: at the radius %.6f with the angular momentum %.6f (off by %.1e)" % (r, r * v[1], off))
    del backend

    # Many particles between two mirrors, with mirrors at the ends of the
    # axis: every one keeps its speed, and the gas its angular momentum
    # and its energy; none leaves the gap.
    gap = ring(4, 50, 0.3, 2.0, 6.0, 8, (SPECULAR, 0.0, 1.0), (SPECULAR, 0.0, 1.0), profile=TURNING, amplitude=0.1, height=3.0, along=6, ends=SPECULAR)
    backend = make(gap.particles)
    Flow(backend, gap, "bird-cells", seed=4)
    start = backend.sums()
    for step in range(1, 41):
        backend.move(step, time_step=1.7)
    end = backend.sums()

    def of(sums):
        n = sum(row[0] for row in sums)
        return sum(row[8] for row in sums) / n, sum(row[4] + row[5] for row in sums) / n, n

    (l0, e0, n0), (l1, e1, n1) = of(start), of(end)
    report.check(
        backend.in_their_cells() and n0 == n1 == gap.particles and abs(l1 - l0) < 1e-10 and abs(e1 / e0 - 1.0) < 1e-12,
        "between two mirrors, 40 flights of many gaps each keep every particle in its ring and lose none, with the angular momentum kept to %.1e and the energy to %.1e" % (abs(l1 - l0), abs(e1 / e0 - 1.0)),
    )
    del backend


def check_the_ends(report):
    from flow_backends import FlowCpu

    backend = FlowCpu(1)
    cases = (
        # height, ends, z, speed -> z, speed
        (2.0, PERIODIC, 2.5, 1.0, 0.5, 1.0), (2.0, PERIODIC, -0.5, -1.0, 1.5, -1.0),
        (2.0, PERIODIC, 7.25, 1.0, 1.25, 1.0), (2.0, SPECULAR, 2.5, 1.0, 1.5, -1.0),
        (2.0, SPECULAR, -0.5, -1.0, 0.5, 1.0), (2.0, SPECULAR, 4.5, 1.0, 0.5, 1.0),
        (2.0, SPECULAR, 6.5, 1.0, 1.5, -1.0), (2.0, SPECULAR, 1.5, 1.0, 1.5, 1.0),
    )
    faults = 0
    for height, ends, z, speed, to, then in cases:
        at, after = backend.folded(z, height, ends, speed)
        if abs(at - to) > 1e-12 or after != then:
            faults += 1
    report.check(faults == 0, "a height past the ends of the axis is brought back, by a turn round or by mirrors: %d cases, %d faults" % (len(cases), faults))


def check_the_rings(make, report, particles):
    """A gas at rest in a cylinder filled to its axis: its rings go from a
    hundredth of the mean volume to twice it, and the collisions of one
    step are those of the number density one. Counted for rings of one
    volume they would be a third more."""
    shells = 100
    per_cell = max(200, particles // shells)
    gap = ring(1, per_cell, 0.3, 0.0, 50.0, shells, (SPECULAR, 0.0, 1.0), (DIFFUSE, 0.0, 1.0))
    backend = make(gap.particles)
    for name, how in (("bird-cells", None), ("hdsmc-3", "cells"), ("hdsmc-2", "slots")):
        f = Flow(backend, gap, name, seed=7, how=how)
        steps = 4
        for _ in range(steps):
            f.step()
        made = f.counted()["collisions"]
        expected = 0.5 * gap.particles * gap.fraction * steps
        counts = backend.counts()
        even = sum((c - per_cell * (2 * s + 1) / shells) ** 2 / (per_cell * (2 * s + 1) / shells) for s, c in enumerate(counts)) / shells
        report.check(
            abs(made / expected - 1.0) < 4.0 / math.sqrt(expected) + 2.0 * shells / gap.particles and even < 1.6,
            "%s in a cylinder filled to its axis: %.0f collisions in %d steps, against %.0f for the number density one (%+.2f%%); the rings hold what their volume asks (%.2f of the scatter squared)"
            % (name, made, steps, expected, 100.0 * (made / expected - 1.0), even),
        )
    del backend


def check_one_body(make, report, particles):
    """Between two cylinders that turn as one body, with collisions: the
    gas turns with them, and is denser outwards as exp(w^2 r^2 / 2)."""
    inner, outer, shells = 4.0, 12.0, 40
    turn = 0.08
    per_cell = max(200, particles // shells)
    gap = ring(1, per_cell, 0.3, inner, outer, shells, (DIFFUSE, turn * inner, 1.0), (DIFFUSE, turn * outer, 1.0), profile=TURNING, amplitude=turn)
    backend = make(gap.particles)
    f = Flow(backend, gap, "hdsmc-3", seed=9, how="cells")
    for _ in range(300):
        f.step()
    sums = None
    looks = 200
    for _ in range(looks):
        f.step()
        sums = flow.added(sums, backend.sums())
    width = gap.width
    worst_speed = worst_density = 0.0
    law = [math.exp(0.5 * turn**2 * gap.centre(s) ** 2) for s in range(shells)]
    held = [row[0] / (2.0 * gap.centre(s) * width) for s, row in enumerate(sums)]
    scale = sum(h * gap.centre(s) for s, h in enumerate(held)) / sum(l * gap.centre(s) for s, l in enumerate(law))
    for s, row in enumerate(sums):
        worst_speed = max(worst_speed, abs(row[2] / row[0] - turn * gap.centre(s)))
        worst_density = max(worst_density, abs(held[s] / (scale * law[s]) - 1.0))
    scatter = 1.0 / math.sqrt(per_cell * looks / 10.0)
    report.check(
        worst_speed < 6.0 * scatter and worst_density < 6.0 * scatter,
        "between two cylinders that turn as one body the gas turns with them (the worst shell is off by %.4f in its velocity) and is as dense as the law says (the worst by %.2f%%; the wall is %.1f%% denser than the inner one)"
        % (worst_speed, 100.0 * worst_density, 100.0 * (law[-1] / law[0] - 1.0)),
    )
    del backend


def check_the_strength_of_a_ring(make, report):
    """A gas given the velocity along the radius of one ring of vortices,
    of the height 0.4: its strength is found as half that, as the
    solver's measure has it, and the other rings as nothing."""
    cells = 12
    per_cell = 60
    gap = ring(2, per_cell, 0.3, 30.0, 42.0, cells, (DIFFUSE, 0.0, 1.0), (DIFFUSE, 0.0, 1.0), height=12.0, along=cells, ends=SPECULAR, averaged=200)
    backend = make(gap.particles)
    Flow(backend, gap, "bird-cells", seed=11)
    for i in range(gap.particles):
        r, z, v = backend.one_particle(i)
        shell = min(cells - 1, int((r - 30.0) / gap.width))
        layer = min(cells - 1, int(z / 12.0 * cells))
        sign = 1.0 if i < gap.per_copy else -1.0
        v[0] = sign * 0.4 * math.sin(math.pi * (shell + 0.5) / cells) * math.cos(2.0 * math.pi * (layer + 0.5) / cells)
        backend.put_one_particle(i, r, z, v)
    backend.forget_the_cells()
    backend.look_at_the_cells()
    backend.look_at_the_cells()
    found = backend.rings(cells, cells, 4)
    sums, held = backend.cells_looked_at()
    shapes = [
        [math.sin(math.pi * (s + 0.5) / cells) * math.cos(n * math.pi * (l + 0.5) / cells) for l in range(cells) for s in range(cells)]
        for n in range(1, 5)
    ]
    by_hand = [
        [2.0 / cells**2 * sum(sums[copy * cells**2 + c] / held[copy * cells**2 + c] * shape[c] for c in range(cells**2)) for shape in shapes]
        for copy in range(2)
    ]
    off = max(abs(a - b) for row, other in zip(found, by_hand) for a, b in zip(row, other))
    report.check(
        off < 1e-12 and abs(found[0][1] - 0.2) < 1e-9 and abs(found[1][1] + 0.2) < 1e-9 and max(abs(found[0][m]) for m in (0, 2, 3)) < 1e-9,
        "a ring of vortices of the height 0.4 is found with the strength %.6f in one copy and %.6f in the other, which turns the other way, and the other rings with nothing (the worst %.1e)"
        % (found[0][1], found[1][1], max(abs(found[0][m]) for m in (0, 2, 3))),
    )
    del backend


def check_a_step_of_the_vortices(make, report):
    """The flow of the vortices for a few steps: the particles in their
    rings, the cells counted by their mean, and the collisions those of
    the collision fraction."""
    gap = cylinders.rings_of_vortices(1, 42, 0.3, 1.9)
    backend = make(gap.particles)
    faults = []
    for name, how in (("bird-cells", None), ("hdsmc-3", "cells")):
        f = Flow(backend, gap, name, seed=13, how=how)
        steps = 20
        for _ in range(steps):
            f.step()
        counted = f.counted()
        expected = 0.5 * gap.particles * gap.fraction * steps
        if not backend.in_their_cells() or abs(counted["collisions"] / expected - 1.0) > 0.02:
            faults.append(name)
        said = "%.0f collisions in %d steps against %.0f, %.1f in a thousand of cells over the longest step" % (
            counted["collisions"], steps, expected, 1000.0 * counted["over_the_longest_step"] / counted["collisions"])
    report.check(not faults, "the flow of the vortices, 120 by 120 rings of 42 particles: every particle in its ring after 20 steps, and hdsmc-3 makes " + said)
    del backend


def check_the_torque(make, report, particles, zeta=0.3, speed=1.5409, names=("bird-cells", "hdsmc-3"), time=800.0):
    """The torque of the solver's Test 9 at its fastest speed, over half
    its time. Eight runs of the solver of 100 000 particles have an error
    of 0.0011 there."""
    per_cell = 500
    copies = max(1, particles // (200 * per_cell))
    gap = cylinders.turning_cylinder(copies, per_cell, zeta, speed)
    backend = make(gap.particles)
    scatter = 0.0011 * math.sqrt(8.0 * 100000.0 / gap.particles * 1600.0 / time)
    for name in names:
        f = Flow(backend, gap, name, seed=15, how=None if name.startswith("bird") else "cells")
        found, _, _ = cylinders.torque_between(f, time=time)
        expected = cylinders.torque_by_the_step(name, gap)
        report.check(
            abs(found - expected) < 4.0 * scatter + 0.003,
            "the torque between two cylinders, %s at the step %.1f and the speed %.4f: %.4f of that of a slow flow that sticks, against %.4f by the equations with the gas of its step (%+.1f scatters of %.4f)"
            % (name, zeta, speed, found, expected, (found - expected) / scatter, scatter),
        )
    del backend


def check_the_spin_up(make, report, particles, zeta=0.3, names=("hdsmc-3",)):
    """The mixture of the solver's Test 12. Sixteen runs of the solver of
    200 000 particles give a spin-up time of 68.6 with an error of 0.15
    and a time of separation of 170.5 with an error of 1.1, at a very
    short step; no method is off those by more than a hundredth at this
    step."""
    per_cell = 2000
    copies = max(1, particles // (100 * per_cell))
    gap = cylinders.mixture_spun_up(copies, per_cell, zeta)
    backend = make(gap.particles)
    less = math.sqrt(16.0 * 200000.0 / gap.particles)
    for name in names:
        f = Flow(backend, gap, name, seed=17, how="cells")
        found = cylinders.spun_up(f)
        wall = found["rings"][-1]
        report.check(
            abs(found["spin_up"] - 68.5) < 4.0 * 0.2 * less + 0.7 and abs(found["separation"] - 170.0) < 4.0 * 1.1 * less + 1.7
            and abs(wall[1][0] / wall[2][0] - 1.0) < 0.02 and abs(wall[1][1] / wall[2][1] - 1.0) < 0.02,
            "a mixture spun up, %s at the step %.1f: it turns with the wall in the time %.2f (the solver: 68.6) and its gases come apart in %.1f (the solver: 170.5); in the end the argon at the wall is %.3f of its mean against %.3f by the law, and the helium %.3f against %.3f"
            % (name, zeta, found["spin_up"], found["separation"], wall[1][0], wall[2][0], wall[1][1], wall[2][1]),
        )
    del backend


def all_cylinder_checks(make, particles, say=print, long=False):
    report = Report(say)
    check_flight_between_cylinders(make, report)
    check_the_ends(report)
    check_the_rings(make, report, particles)
    check_one_body(make, report, min(particles, 200000))
    check_the_strength_of_a_ring(make, report)
    check_a_step_of_the_vortices(make, report)
    if long:
        check_the_torque(make, report, particles)
        check_the_spin_up(make, report, particles)
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 400000
    result = all_cylinder_checks(FlowCpu, count, long=len(sys.argv) > 2)
    print("%d checks, %d failed" % (len(result.lines), result.failed))
    sys.exit(1 if result.failed else 0)
