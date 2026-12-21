"""The checks of the gas whose collisions are followed along their path
(kernels.h, gases.py): that

  * the theory's integrals give the collision integrals of the published
    table of Hirschfelder, Curtiss and Bird where the force is not cut
    off, and do not move when their points are doubled;
  * a path that is followed turns a pair by the angle that the integral
    gives, the nearer the shorter its stride, and the viscosity made of
    the paths is that of the theory, with the path taken in steps of one
    length of time or of one length of way;
  * in a gas, pairs of one relative speed pass the test as often as their
    rate over the bound says, are turned on average as the theory says,
    to every side alike, and keep their momentum and their energy;
  * the pairs of a gas at rest pass the test as often as the mean rate
    over the bound says;
  * the collisions of a flow keep the momentum and the energy;
  * Bird's scheme in batches and the rounds, with the pairs put to the
    test first or not, leave the same gas, bit for bit;
  * the force of argon from a table (argon_force.py) has the well that is
    printed for it and makes a gas as viscous as argon is measured to be,
    from 100 to 8000 kelvin, and stands every check above but those of the
    paths by way;
  * (long) a shear wave dies at the viscosity of the theory.

The first three are of the laptop's kernels wherever this is run, as the
plans of a cell are. Run as `python3 path_checks.py [particles] [long]`.
"""

import ctypes
import math
import sys

import argon_force
import flow
import gases
import path_theory
from checks import Report
from flow import DIFFUSE, PERIODIC, TESTED_BATCHES, WAYS_OF_THE_BATCHES, Flow, totals
from flow_checks import check_the_same_gas, check_the_viscosity

# The collision integral of the viscosity for the force of Lennard-Jones,
# by the temperature over the depth of the well: Hirschfelder, Curtiss and
# Bird, Molecular Theory of Gases and Liquids, Table I-M.
OF_THE_TABLE = ((2.0, 1.175), (2.5, 1.093), (3.0, 1.039), (5.0, 0.9269), (10.0, 0.8242))
FAR = 6.0
# The viscosity of dilute argon in micropascal seconds, by the kelvin: the
# reference of Sotiriadou, Antoniadis, Assael and Huber (2025), which is
# good to 0.12%.
OF_ARGON = ((100.0, 8.132), (300.0, 22.684), (1000.0, 55.483), (2000.0, 88.658), (5000.0, 165.466), (8000.0, 229.843))


def check_the_theory(report):
    worst = 0.0
    for well, table in OF_THE_TABLE:
        worst = max(worst, abs(path_theory.collision_integral(well, FAR) / table - 1.0))
    report.check(
        worst < 1e-3,
        "the collision integrals of the force of Lennard-Jones, reaching %.0f diameters: those of the published table at %d temperatures, to %.1e of each"
        % (FAR, len(OF_THE_TABLE), worst),
    )
    for gas in (gases.atoms_followed(), gases.argon()):
        coarse = path_theory.integrals_of_the_gas(gas.well, gas.reach, force=gas.force)
        fine = path_theory.integrals_of_the_gas(gas.well, gas.reach, 256, 384, gas.force)
        moved = max(abs(a / b - 1.0) for a, b in zip(coarse, fine))
        report.check(
            moved < 1e-4,
            "the two integrals of %s, %.5f and %.5f: with twice the points they move by %.1e; an atom meets another %.3f times in a unit of time, and the viscosity is %.5f"
            % (gas.name, coarse[0], coarse[1], moved, gas.meetings, gas.viscosity),
        )


def check_the_force_of_argon(report):
    lowest, at = min((argon_force.energy_in_kelvin(0.37 + 2e-5 * i), 0.37 + 2e-5 * i) for i in range(600))
    table = argon_force.table(gases.REACH)
    end = argon_force.energy_in_kelvin(gases.REACH * argon_force.DIAMETER)
    worst = 0.0
    for i in range(90):
        r = 0.42 + 0.0233 * i
        there = (argon_force.energy_in_kelvin(r * argon_force.DIAMETER) - end) / argon_force.DEPTH
        worst = max(worst, abs(table.energy(r * r) - there) / max(1.0, abs(there)))
    report.check(
        abs(lowest + 143.123) < 1e-3 and abs(at - 0.3762) < 1e-4 and worst < 2e-6,
        "the force of argon: its well is %.3f kelvin deep at %.4f nm, as printed; the energy of its table is that of the formula to %.1e"
        % (-lowest, at, worst),
    )
    found = []
    for kelvin, measured in OF_ARGON:
        # Micropascal seconds for an atom of 39.948 and a diameter in
        # angstrom; the second term of the theory as in gases.py.
        second, third = path_theory.integrals_of_the_gas(kelvin / argon_force.DEPTH, gases.REACH, 64, 96, table)
        more = 1.0 + 3.0 / 196.0 * (2.0 * third / second - 7.0) ** 2
        diameter = 10.0 * argon_force.DIAMETER
        found.append(2.66957 * math.sqrt(39.948 * kelvin) / (diameter * diameter * 0.5 * gases.REACH**2 * second) * more / measured - 1.0)
    report.check(
        max(abs(x) for x in found) < 8e-3 and max(abs(x) for x in found[1:]) < 3e-3,
        "the viscosity of argon by its own force, cut off at %.1f diameters, over the measured one: %s"
        % (gases.REACH, ", ".join("%+.2f%% at %.0f K" % (100.0 * x, kelvin) for x, (kelvin, _) in zip(found, OF_ARGON))),
    )


def _off(cosine, sine, angle):
    by = abs(math.atan2(sine, cosine) - math.atan2(math.sin(angle), math.cos(angle)))
    return min(by, 2.0 * math.pi - by)


def check_the_paths(cpu, report):
    """Path by path, and then the integral of the viscosity made of the
    paths, with the pairs that pass the test of a gas at rest counted for
    the steps."""
    for gas, by_way, said, of_an_angle, of_the_integral in (
        (gases.atoms_followed(), False, "time", 3e-4, 5e-5), (gases.atoms_followed(), True, "way", 2e-3, 1.5e-4),
        # One of the pairs of argon all but circles, and is off by more: by
        # a quarter at half the stride, as the others are.
        (gases.argon(), False, "time", 1e-3, 5e-5),
    ):
        reach = gas.reach
        found = {}
        for stride in (2.0 * gas.stride, gas.stride):
            worst = 0.0
            of_paths = of_theory = steps = pairs = long = 0.0
            most = 0
            for point, weight in path_theory.points_of_gauss(48):
                g = 6.0 * point
                energy = gas.well * g * g
                a = b = c = d = 0.0
                for beta, across in path_theory.points_of_gauss(64):
                    cosine, sine, taken = cpu.path(beta * reach, energy, reach, stride, by_way, gas.force)
                    angle = path_theory.angle_of_a_pair(beta * reach, energy, reach, force=gas.force)
                    # Below the depth of the well two atoms can circle each
                    # other, and the angle then hangs on the last digit.
                    if energy > 1.0:
                        worst = max(worst, _off(cosine, sine, angle))
                    a += across * 2.0 * beta * sine * sine
                    b += across * 2.0 * beta * math.sin(angle) ** 2
                    c += across * 2.0 * beta * taken
                    d += across * 2.0 * beta * (1.0 if taken > 4.0 * reach / stride else 0.0)
                    # A pair with next to no energy is one in a million
                    # millions, and is let go at the most steps.
                    if energy > 1e-3:
                        most = max(most, taken)
                of_paths += weight * math.exp(-g * g) * g**7 * a
                of_theory += weight * math.exp(-g * g) * g**7 * b
                steps += weight * math.exp(-g * g) * g**3 * c
                long += weight * math.exp(-g * g) * g**3 * d
                pairs += weight * math.exp(-g * g) * g**3
            found[stride] = (worst, of_paths / of_theory - 1.0, steps / pairs, most, long / pairs)
        coarse, fine = found[2.0 * gas.stride], found[gas.stride]
        report.check(
            fine[0] < of_an_angle and fine[0] < 0.5 * coarse[0],
            "%s: a path followed in steps of one length of %s, at a stride of %.3f diameters, turns a pair by the angle of the integral, to %.1e at the worst of 3072 pairs; at twice the stride, to %.1e"
            % (gas.name, said, gas.stride, fine[0], coarse[0]),
        )
        report.check(
            abs(fine[1]) < of_the_integral,
            "the integral of the viscosity made of such paths is the theory's to %+.1e; a collision takes %.0f steps of its path on average and %d at the most, and %.1e of the collisions take more than twice the steps of a straight path through the middle"
            % (fine[1], fine[2], fine[3], fine[4]),
        )


def check_the_collisions_of_a_speed(make_cpu, report, pairs=400000):
    """Pairs of one relative speed, head on along x, each put to the test
    and made by the kernel that the flows use."""
    cpu = make_cpu(2 * pairs)
    for speed, gas in (
        (1.0, gases.atoms_followed()), (2.0, gases.atoms_followed()), (4.0, gases.atoms_followed()),
        (2.0, gases.atoms_followed_by_way()), (1.0, gases.argon()), (4.0, gases.argon()),
    ):
        cpu.set_gas(gas.numbers())
        one = [0.5 * speed + 0.3, -0.2, 0.1, -0.5 * speed + 0.3, -0.2, 0.1]
        ctypes.memmove(cpu.velocities, (ctypes.c_double * (6 * pairs))(*(one * pairs)), 48 * pairs)
        cpu.k0, cpu.k1 = 1000 + int(speed), 18 if gas.by_way else 17
        cpu.collide_pairs(pairs)
        v = list(cpu.velocities)
        passed = 0
        sines = sides = up = 0.0
        kept = 0.0
        for p in range(pairs):
            a, b = v[6 * p : 6 * p + 3], v[6 * p + 3 : 6 * p + 6]
            if a[0] == one[0] and a[1] == one[1]:
                continue
            passed += 1
            g = [x - y for x, y in zip(a, b)]
            length = math.sqrt(sum(x * x for x in g))
            cosine = g[0] / length
            sines += 1.0 - cosine * cosine
            sides += g[1] / speed
            up += g[2] / speed
            kept = max(
                kept, abs(length / speed - 1.0),
                max(abs(x + y - m) for x, y, m in zip(a, b, (0.6, -0.4, 0.2))),
            )
        chance = speed / gas.numbers()[2]
        scatter = math.sqrt(chance * (1.0 - chance) / pairs)
        energy = 0.25 * gas.well * speed * speed
        # Slow pairs can circle each other, and their angle then swings
        # many times over a little of the circle that they meet in.
        across = 800 if energy < 1.0 else 96
        square = path_theory.share_turned(energy, gas.reach, lambda angle: math.sin(angle) ** 2, across, gas.force)
        fourth = path_theory.share_turned(energy, gas.reach, lambda angle: math.sin(angle) ** 4, across, gas.force)
        of_the_mean = math.sqrt((fourth - square * square) / passed)
        of_a_side = math.sqrt(0.5 * square / passed)
        report.check(
            abs(passed / pairs - chance) < 4.0 * scatter
            and abs(sines / passed - square) < 4.0 * of_the_mean
            and abs(sides / passed) < 4.0 * of_a_side
            and abs(up / passed) < 4.0 * of_a_side
            and kept < 1e-12,
            "pairs of %s at the relative speed %.0f: %.4f pass the test, against %.4f (%+.1f scatters); the square of the sine of their turn is %.5f on average, against %.5f by the theory (%+.1f scatters); they are turned to every side alike (%+.1f and %+.1f scatters) and keep momentum and energy to %.0e"
            % (
                gas.name, speed, passed / pairs, chance, (passed / pairs - chance) / scatter, sines / passed,
                square, (sines / passed - square) / of_the_mean, sides / passed / of_a_side,
                up / passed / of_a_side, kept,
            ),
        )
    del cpu


def check_the_test_of_a_pair(make, report, particles):
    """In a gas at rest, with no flight, one step of Nanbu's scheme: a
    particle is in one pair at the most, so the particles that changed are
    twice the pairs that passed."""
    gas = gases.atoms_followed()
    layers, per_cell = 20, max(1000, particles // 40)
    gap = flow.gas_at_rest(2, layers, per_cell, 0.5, (PERIODIC, 0.0, 1.0), (PERIODIC, 0.0, 1.0), gas=gas, flies=False)
    backend = make(gap.particles)
    f = Flow(backend, gap, "nanbu", seed=51, how="cells")
    start = backend.copy()
    f.step()
    pairs = f.counted()["collisions"]
    passed = 0.5 * backend.changed_since(start) / pairs
    expected = gas.meetings / gap.bound
    scatter = math.sqrt(expected * (1.0 - expected) / pairs)
    report.check(
        abs(passed - expected) < 4.0 * scatter + 2.0 / per_cell,
        "%s: %.5f of %.0f pairs pass the test, against %.5f for the rate of a pair over the bound (%+.1f scatters)"
        % (gas.name, passed, pairs, expected, (passed - expected) / scatter),
    )
    del backend


def check_what_is_kept(make, report):
    ways = (
        ("bird-cells", None), ("bird-batches", (True, 0, False)), ("bird-batches", TESTED_BATCHES),
        ("hdsmc-3", "slots"), ("hdsmc-3", "tested"), ("hdsmc-3", "cells"), ("nanbu-16", "tested"),
    )
    for gas in (gases.atoms_followed(), gases.atoms_followed_by_way(), gases.argon()):
        gap = flow.gas_at_rest(20, 20, 200, 0.3, (DIFFUSE, 0.3, 1.2), (DIFFUSE, -0.3, 0.8), gas=gas)
        backend = make(gap.particles)
        worst = (0.0, "")
        for name, how in ways:
            f = Flow(backend, gap, name, seed=53, how=how)
            for _ in range(3):
                kept = []
                f.step(between=lambda: kept.append(backend.sums()))
                a, b = totals(kept[0]), totals(backend.sums())
                off = max([abs(x - y) for x, y in zip(a["velocity"], b["velocity"])] + [abs(b["energy"] / a["energy"] - 1.0)])
                if off > worst[0]:
                    worst = (off, name)
        del backend
        report.check(
            worst[0] < 1e-12,
            "the collisions of %s keep the momentum and the energy of a flow, in %d ways of making them (the worst is off by %.1e)"
            % (gas.name, len(ways), worst[0]),
        )


def check_the_carried(make, report, gap=None):
    """The pairs that a round does not see to their end: some are
    carried at every budget that a path can outlast, fewer at a longer
    one, and when the step is over none is left and no particle is held."""
    gap = gap or flow.sheared_gas(4, 3000, 2.4, gas=gases.atoms_followed())
    backend = make(gap.particles)
    carried = []
    free = True
    for way in ("unwaited 0.1", "unwaited 1.5", "unwaited 4"):
        f = Flow(backend, gap, "hdsmc-3-6", seed=23, how=way)
        backend.carried_at_the_most = backend.carried_in_all = 0
        for _ in range(2):
            f.step()
        free = free and backend.every_particle_is_free()
        carried.append((backend.carried_in_all, backend.carried_at_the_most, f.scheme.budget))
    made = f.counted()["collisions"]
    report.check(
        free and carried[0][0] > carried[1][0] > carried[2][0] and carried[1][0] > 0,
        "the third order with a step of 2.4 in six parts, %d pairs asked in two steps: %s; no particle is held when a step is over"
        % (made, "; ".join("with %d steps for a path %d pairs carried, %d at once at the most" % (b, a, m) for a, m, b in carried)),
    )


def all_path_checks(make, particles, say=print, long=False, particles_of_the_wave=None):
    from flow_backends import FlowCpu

    report = Report(say)
    check_the_theory(report)
    check_the_force_of_argon(report)
    check_the_paths(FlowCpu(16), report)
    check_the_collisions_of_a_speed(FlowCpu, report)
    check_the_test_of_a_pair(make, report, particles)
    check_what_is_kept(make, report)
    gas = gases.atoms_followed()
    # The rounds that carry their slow pairs, with paths of a tenth of a
    # straight one, so that most pairs are carried, and of one and a half.
    by = ("packed", "tested", "unwaited 0.1", "unwaited 1.2", "cells")
    check_the_same_gas(
        make, report,
        [flow.sheared_gas(60, 40, 0.3, gas=gas), flow.sheared_gas(2, 3000, 0.3, gas=gas)],
        ways=WAYS_OF_THE_BATCHES + (TESTED_BATCHES,), by=by,
    )
    # The same with a step made in parts, and with the force of argon.
    check_the_same_gas(
        make, report,
        [flow.sheared_gas(60, 40, 2.4, gas=gas), flow.sheared_gas(2, 3000, 2.4, gas=gas), flow.sheared_gas(60, 40, 2.4, gas=gases.argon())],
        ways=(TESTED_BATCHES,), by=by, names=("nanbu-3", "hdsmc-2-5", "hdsmc-3-6"),
    )
    check_the_carried(make, report)
    if long:
        check_the_viscosity(
            make, report, particles_of_the_wave or particles, gas=gas,
            names=("bird-batches", "hdsmc-3"), allowed=0.004,
        )
        check_the_viscosity(
            make, report, particles_of_the_wave or particles, gas=gases.atoms_followed_by_way(),
            names=("hdsmc-3",), allowed=0.004,
        )
        check_the_viscosity(
            make, report, particles_of_the_wave or particles, gas=gases.argon(),
            names=("bird-batches", "hdsmc-3"), allowed=0.004,
        )
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 400000
    result = all_path_checks(FlowCpu, count, long=len(sys.argv) > 2)
    print("%d checks, %d failed" % (len(result.lines), result.failed))
    sys.exit(1 if result.failed else 0)
