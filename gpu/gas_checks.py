"""The checks of the gases and of the flows that came after the first
three: on whichever backend is given, that

  * a pair of hard spheres, of variable hard spheres, of variable soft
    spheres and of argon and helium passes the test as often as its rate
    over the bound says;
  * the collisions of every such gas keep the momentum and the energy,
    with the masses of two kinds;
  * Bird's scheme in batches and the rounds made in three ways leave the
    same gas, bit for bit, in such a gas as in Maxwell molecules;
  * Maxwell molecules turned as soft spheres are lose their stress at the
    rate of the viscosity that the theory gives them exactly;
  * a shear wave in hard spheres dies as the solver's does (Test 5);
  * the gas between a hot wall and a cold one conducts heat as the
    solver's does (Test 6);
  * a beam through a slab is left what the step of each contestant leaves
    of it (Test 8);
  * argon drifting through helium comes to rest at the rate that the step
    of each contestant gives (Test 7), and the two gases mix at the rate
    of their diffusion (Test 13).

Run as `python3 gas_checks.py [particles] [long]` for the laptop; `long`
adds the flows that take minutes there.
"""

import math
import sys

import flow
import gases
import mixtures
from checks import Report
from flow import DIFFUSE, PERIODIC, Flow, totals
from flow_checks import check_the_same_gas, check_the_viscosity, check_what_a_step_leaves

CONTESTANTS = ("bird-cells", "nanbu", "hdsmc-2", "hdsmc-3")


def _how(name):
    return None if name.startswith("bird") else "cells"


def check_the_test_of_a_pair(make, report, particles):
    """In a gas at rest, with no flight, one step of Nanbu's scheme: a
    particle is in one pair at the most, so the particles that changed are
    twice the pairs that passed."""
    layers, per_cell = 20, max(1000, particles // 40)
    for gas in (gases.hard_spheres(), gases.variable_hard_spheres(), gases.variable_soft_spheres(), gases.ArgonAndHelium()):
        gap = flow.gas_at_rest(2, layers, per_cell, 0.5, (PERIODIC, 0.0, 1.0), (PERIODIC, 0.0, 1.0), gas=gas, flies=False)
        backend = make(gap.particles)
        f = Flow(backend, gap, "nanbu", seed=51, how="cells")
        start = backend.copy()
        f.step()
        pairs = f.counted()["collisions"]
        passed = 0.5 * backend.changed_since(start) / pairs
        # The mean rate of a pair is one in every gas.
        expected = 1.0 / gap.bound
        scatter = math.sqrt(expected * (1.0 - expected) / pairs)
        report.check(
            abs(passed - expected) < 4.0 * scatter + 2.0 / per_cell,
            "%s: %.5f of %.0f pairs pass the test, against %.5f for the rate of a pair over the bound (%+.1f scatters)"
            % (gas.name, passed, pairs, expected, (passed - expected) / scatter),
        )
        del backend


def check_what_the_gases_keep(make, report):
    worst = (0.0, "")
    for gas in (gases.hard_spheres(), gases.variable_soft_spheres(), gases.ArgonAndHelium()):
        gap = flow.gas_at_rest(20, 20, 200, 0.3, (DIFFUSE, 0.3, 1.2), (DIFFUSE, -0.3, 0.8), gas=gas)
        backend = make(gap.particles)
        masses = gas.masses if gas.kinds > 1 else None
        for name, how in (("bird-cells", None), ("bird-batches", (True, 0, False)), ("hdsmc-3", "slots"), ("hdsmc-3", "cells"), ("nanbu-16", "packed")):
            f = Flow(backend, gap, name, seed=53, how=how)
            for _ in range(3):
                kept = []
                f.step(between=lambda: kept.append(backend.sums()))
                after = backend.sums()
                if masses:
                    (m0, e0), (m1, e1) = mixtures.momentum_and_energy(kept[0], masses), mixtures.momentum_and_energy(after, masses)
                else:
                    a, b = totals(kept[0]), totals(after)
                    (m0, e0), (m1, e1) = (a["velocity"], a["energy"]), (b["velocity"], b["energy"])
                off = max([abs(x - y) for x, y in zip(m0, m1)] + [abs(e1 / e0 - 1.0)])
                if off > worst[0]:
                    worst = (off, "%s in %s" % (name, gas.name))
        del backend
    report.check(worst[0] < 1e-12, "the collisions of hard spheres, of soft spheres and of argon with helium keep the momentum and the energy (the worst is off by %.1e)" % worst[0])


def check_the_heat(make, report, particles, zeta=0.3, names=("bird-cells", "hdsmc-3"), gas=None, settle=600.0, time=1300.0):
    """The gas between a hot wall and a cold one, as in the solver's Test
    6: the heat conduction over that of the theory. The solver finds it a
    hundredth low for every method, which the plan lays to the layers at
    the walls; one run of the solver, of 400 000 particles, has a scatter
    of 0.011 in it."""
    per_cell = 500
    copies = max(1, particles // (200 * per_cell))
    gap = flow.heated_gas(copies, per_cell, zeta, gas=gas)
    backend = make(gap.particles)
    scatter = 0.011 * math.sqrt(400000.0 / gap.particles)
    for name in names:
        f = Flow(backend, gap, name, seed=61, how=_how(name))
        found = heat_conduction(f, settle, time)
        expected = flow.coefficient_by_the_step(name, gap.time_step, 1.0 / gap.gas.time_of_the_heat_flux)
        report.check(
            abs(found - 0.992 * expected) < 4.0 * scatter + 0.006,
            "the heated gas of %s, %s at the step %.1f: a heat conduction of %.4f of the theory's, against %.4f by its step (the solver finds 0.991 of that; %+.1f scatters of %.4f from there)"
            % (gap.gas.name, name, zeta, found, expected, (found - 0.992 * expected) / scatter, scatter),
        )
    del backend


def heat_conduction(f, settle, time, every=None):
    """Runs a heated gas to its steady state and on, and gives its heat
    conduction over that of the theory."""
    gap, backend = f.gap, f.backend
    every = every or max(1, int(round(0.5 / gap.time_step)))
    for _ in range(int(math.ceil(settle / gap.time_step))):
        f.step()
    after = before = None
    looks = 0
    for step in range(1, int(round(time / gap.time_step)) + 1):
        if step % every == 0:
            kept = []
            f.step(between=lambda: kept.append(backend.sums()))
            before = flow.added(before, kept[0])
            after = flow.added(after, backend.sums())
            looks += 1
        else:
            f.step()
    return flow.conduction_of_the_heated_gas(after, before, gap, looks)


def beam_left(f, settle=30.0, time=60.0):
    """Runs the beam to its steady state and on; gives what is left of it
    in each cell, and the number density of the cells."""
    gap, backend = f.gap, f.backend
    for _ in range(int(math.ceil(settle / gap.time_step))):
        f.step()
    f.sent = 0
    sums = None
    steps = int(round(time / gap.time_step))
    for _ in range(steps):
        f.step()
        sums = flow.added(sums, backend.sums())
    return flow.share_of_the_beam(sums, f.sent, gap, steps * gap.time_step), flow.number_density_of_the_layers(sums, gap)


def check_the_beam(make, report, particles, zeta=0.3, names=CONTESTANTS):
    """The beam of the solver's Test 8: what is left of it in the cell at
    2.25 free paths, against what the step of each contestant leaves.
    Nanbu's scheme leaves two thirds of what the law does there."""
    per_cell = 2500
    copies = max(1, particles // (8 * per_cell))
    gap = flow.beam_through_a_slab(copies, per_cell, zeta)
    backend = make(gap.particles)
    for name in names:
        f = Flow(backend, gap, name, seed=71, how=_how(name))
        left, density = beam_left(f)
        by_the_law = flow.share_of_the_beam_by_the_law(density, gap)
        by_the_steps = flow.share_of_the_beam_by_the_steps(name, density, gap)
        # One run of the solver, of 20 000 particles, has a scatter of
        # 0.0056 at this depth.
        scatter = 0.0056 * math.sqrt(20000.0 / gap.particles)
        report.check(
            abs(left[4] - by_the_steps[4]) < 4.0 * scatter + 0.001,
            "the beam, %s at the step %.1f: %.4f of it is left at 2.25 free paths, against %.4f by its steps and %.4f by the law (%+.1f scatters of %.4f)"
            % (name, zeta, left[4], by_the_steps[4], by_the_law[4], (left[4] - by_the_steps[4]) / scatter, scatter),
        )
    del backend


def drift_rate(f, time=5.0):
    """Runs two gases adrift for the time given; gives the rate at which
    their drift dies over the exact rate."""
    gap, backend = f.gap, f.backend
    drift = mixtures.Drift(gap, mixtures.drift_between(backend.sums()))
    for step in range(1, int(round(time / gap.time_step)) + 1):
        f.step()
        drift.look(step, mixtures.drift_between(backend.sums()))
    return drift.over_the_exact()


def check_the_drift(make, report, particles, zeta=0.3, names=CONTESTANTS):
    """Argon drifting through helium, as in the solver's Test 7. One run
    of the solver, of 200 000 particles, has a scatter of 0.012 in it."""
    per_cell = 1000
    layers = 20
    copies = max(1, particles // (layers * per_cell))
    gap = flow.two_gases_adrift(copies, layers, per_cell, zeta)
    backend = make(gap.particles)
    scatter = 0.012 * math.sqrt(200000.0 / gap.particles)
    for name in names:
        f = Flow(backend, gap, name, seed=81, how=_how(name))
        found = drift_rate(f)
        expected = mixtures.rate_of_the_drift_by_the_step(name, gap)
        counted = f.counted()
        report.check(
            abs(found - expected) < 4.0 * scatter + 0.002,
            "argon adrift in helium, %s at the step %.1f: the drift dies at %.4f of the exact rate, against %.4f by its step (%+.1f scatters of %.4f; %.0f of %.0f collisions were of cells over the longest step)"
            % (name, zeta, found, expected, (found - expected) / scatter, scatter, counted["over_the_longest_step"], counted["collisions"]),
        )
    del backend


def mixing_rate(f, time=4800.0, looks=40):
    """Runs two gases left to mix; gives their coefficient of diffusion
    over that of the theory, and the first mode at each look."""
    gap, backend = f.gap, f.backend
    mixing = mixtures.Mixing(gap, time)
    mixing.look(0.0, mixtures.first_mode(backend.sums()))
    step = 0
    for look in range(1, looks + 1):
        until = max(step + 1, int(round(look / looks * time / gap.time_step)))
        while step < until:
            f.step()
            step += 1
        mixing.look(step * gap.time_step, mixtures.first_mode(backend.sums()))
    return mixing.over_the_theory(), mixing.modes


def check_the_mixing(make, report, particles, zeta=0.5, names=("bird-cells", "hdsmc-2"), time=2400.0):
    """Argon and helium left to mix, as in the solver's Test 13, for half
    its time. One run of the solver, of 160 000 particles over the whole
    time, has a scatter of 0.011 in it."""
    per_cell = 200
    copies = max(1, particles // (200 * per_cell))
    gap = flow.two_gases_left_to_mix(copies, per_cell, zeta)
    backend = make(gap.particles)
    scatter = 0.011 * math.sqrt(160000.0 / gap.particles) * 2.5
    for name in names:
        f = Flow(backend, gap, name, seed=91, how=_how(name))
        found, modes = mixing_rate(f, time, 20)
        expected = mixtures.diffusion_by_the_step(name, gap, time, 20)
        report.check(
            abs(found - expected) < 4.0 * scatter + 0.005 and abs(modes[0] - 2.0 / math.pi) < 0.002,
            "two gases left to mix, %s at the step %.1f: a coefficient of diffusion of %.4f of the theory's, against %.4f by its step (%+.1f scatters of %.4f); the first mode begins at %.4f"
            % (name, zeta, found, expected, (found - expected) / scatter, scatter, modes[0]),
        )
    del backend


def all_gas_checks(make, particles, say=print, long=False):
    report = Report(say)
    check_the_test_of_a_pair(make, report, particles)
    check_what_the_gases_keep(make, report)
    check_the_same_gas(
        make, report,
        [
            flow.sheared_gas(60, 40, 0.3, gas=gases.hard_spheres()),
            flow.sheared_gas(2, 3000, 0.3, gas=gases.variable_soft_spheres()),
            flow.gas_at_rest(30, 20, 40, 0.3, (DIFFUSE, 0.2, 1.0), (DIFFUSE, 0.0, 1.0), gas=gases.ArgonAndHelium()),
            flow.gas_at_rest(1, 20, 3000, 0.3, (DIFFUSE, 0.2, 1.0), (DIFFUSE, 0.0, 1.0), gas=gases.ArgonAndHelium()),
        ],
    )
    check_what_a_step_leaves(make, report, particles, gas=gases.soft_maxwell_molecules())
    check_the_drift(make, report, particles)
    check_the_beam(make, report, particles)
    if long:
        check_the_viscosity(make, report, particles, gas=gases.hard_spheres(), names=("bird-cells", "hdsmc-3"), allowed=0.006)
        check_the_heat(make, report, particles)
        check_the_mixing(make, report, particles)
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 1000000
    result = all_gas_checks(FlowCpu, count, long=len(sys.argv) > 2)
    print("%d checks, %d failed" % (len(result.lines), result.failed))
    sys.exit(1 if result.failed else 0)
