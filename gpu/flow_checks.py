"""The checks of a flow, which come before any of its timings.

Those of checks.py are of the collision step in cells that all hold the
same number of particles. A flow adds flight, the ends of the gap, the
putting of the particles side by side, and cells that hold what the flow
gives them; so here it is checked, on whichever backend is given, that:

  * the plan of a cell and the places of its pairs are right: a step pairs
    no two particles that have met and no place twice in a round, takes
    each pair from the groups it is to, and over its steps a cell makes
    the collisions that Eq. (29) asks of a cell of its size;
  * after flight every particle lies in the stretch of its cell, and none
    is lost;
  * a gas with no ends keeps its momentum and its energy in flight and
    stays even; a gas at rest between two walls at its temperature stays
    at that temperature and even; and a gas over one sliding wall, with a
    mirror at the far end, takes the velocity of the wall;
  * the collisions of every contestant keep the momentum and the energy;
  * Bird's scheme in batches leaves the very gas of Bird's scheme with one
    thread to a cell, to the last bit, however the batches are made, and
    the rounds made by slots, packed and cell by cell leave the same gas;
  * in a gas of two temperatures every contestant leaves of the stress
    what its scheme is to leave;
  * a shear wave dies at the rate of the viscosity that the step of each
    contestant gives the gas, which is the end to end check of the flow
    against the solver's Test 5.

Run as `python3 flow_checks.py [particles]` for the laptop.
"""

import math
import random
import sys

import flow
from checks import Report
from flow import (
    DIFFUSE, PERIODIC, SPECULAR, WAYS_OF_THE_BATCHES, BirdInAFlow, Flow, RoundsInAFlow,
    rounds_in_a_way,
    numbers_of_a_scheme, totals, what_it_is,
)

EVERY = (
    ("bird-cells", None), ("bird-batches", (True, 0, False)), ("nanbu", "slots"), ("nanbu", "cells"),
    ("nanbu-16", "slots"), ("nanbu-16", "cells"), ("hdsmc-2", "slots"), ("hdsmc-2", "cells"),
    ("hdsmc-3", "slots"), ("hdsmc-3", "cells"), ("nanbu-16", "packed"), ("hdsmc-3", "packed"),
    ("stages-2", "slots"), ("stages-2", "cells"), ("stages-3", "packed"), ("stages-3", "cells"),
)


def _said(how):
    return (" by " + how) if isinstance(how, str) else ""


# ------------------------------------------------------- one cell, on paper


class _OneCell:
    """A cell of `n` particles at a collision fraction of its own."""

    def __init__(self, name, n, zeta):
        self.per_cell = n - 1
        self.zeta = self.fraction = zeta
        self.shape, self.layers, self.start, self.width, self.length, self.averaged = 0, 1, 0.0, 1.0, 1.0, 0
        self.numbers = numbers_of_a_scheme(name, self)


def _looked_through(one, order, n, made):
    """Goes through the pairs of one step of a cell place by place: how
    many places are outside the cell or twice in a round, how many are not
    of the group their pair is to take, and how many pairs had met.

    A pair of the second round leaves two particles in the group 2, one
    that had collided before it and one that had not, and in a gas whose
    pairs can be turned down the two do not have one law. The third round
    is to take as many of the one as of the other, to within one; taking
    more of the one is a fault too."""
    parent = list(range(n))
    group = [0] * n
    fresh_before = [False] * n
    taken = [0, 0]

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    faults = 0
    pairs_of = (made[0], made[1], made[3])
    for number in range(1, order + 1):
        seen = set()
        met = []
        for s in range(pairs_of[number - 1]):
            a, b = one.places(order, number, s, made)
            if a >= n or b >= n or a == b or a in seen or b in seen:
                faults += 1
                continue
            seen.add(a)
            seen.add(b)
            if number == 1:
                groups = (0, 0)
            elif number == 2:
                groups = (1, 0)
            else:
                groups = (2, 0) if s < made[2] else (1, 1)
            if (group[a], group[b]) != groups:
                faults += 1
            if root(a) == root(b):
                faults += 1
            if number == 2:
                fresh_before[b] = True
            elif number == 3 and s < made[2]:
                taken[fresh_before[a]] += 1
            met.append((a, b))
        for a, b in met:
            group[a] = group[b] = number
            parent[root(a)] = root(b)
    if abs(taken[0] - taken[1]) > 1:
        faults += 1
    return faults


def _stages_looked_through(one, order, n, made, sample):
    """The same for the stages of Runge and Kutta: every pair of a round
    lies in the part of the cell that the round is of, and no particle is
    in two of them."""
    rng = random.Random(n * 31 + sample + made[0])
    keys = [rng.getrandbits(32) for _ in range(24)]
    places = [one.place_in_the_order(i, n, keys) for i in range(n)]
    part = set(places[: made[2]])
    about = set(places[: 4 * made[2]])
    faults = 0
    for number, pairs, of in ((1, made[0], part), (2, made[1], part), (3, made[3], about)):
        seen = set()
        for s in range(pairs):
            for particle in one.members(order, number, s, made, n, keys):
                faults += particle not in of or particle in seen
                seen.add(particle)
    return faults


def check_the_plans(one, report):
    """`one` is a laptop backend of any size: the plan and the places are
    asked of it one cell at a time."""
    steps = 600
    faults = cases = 0
    worst = (0.0, "")
    lost_in = []
    for name in ("bird-cells", "nanbu", "hdsmc-2", "hdsmc-3", "stages-2", "stages-3"):
        order, _ = what_it_is(name)
        limit = 1.0 if order == 0 else flow.longest_part(order)
        for n in (2, 3, 4, 5, 7, 8, 12, 20, 33, 50, 100, 500, 3000):
            for part in (0.1, 0.5, 1.0 / 1.2, 1.0):
                zeta = limit * part
                cell = _OneCell(name, n, zeta)
                wanted = one.wanted(n, cell.numbers)
                kept = [random.Random(n * 1000 + int(part * 100)).random() for _ in range(4)] + [0.0] * 3
                sums = [0, 0, 0, 0]
                of_these = steps if n <= 500 else 40
                for step in range(of_these):
                    made, kept = one.plan_of_one(n, cell.numbers, kept)
                    if order > flow.STAGES:
                        if step < 60:
                            faults += _stages_looked_through(one, order, n, made, step)
                        sums = [a + b for a, b in zip(sums, made)]
                        continue
                    if order:
                        faults += _looked_through(one, order, n, made)
                    sums[0] += made[0]
                    sums[1] += made[1] // 2 if order == 3 else made[1]
                    sums[2] += made[2]
                    sums[3] += made[3] - made[2]
                cases += 1
                lost = kept[4]
                if lost > 0.0:
                    lost_in.append((name, n, part))
                    continue
                for k in range(4):
                    # What is owed at the end is at the most MOST_OWED.
                    off = abs(sums[k] - wanted[k] * of_these) - 5.0
                    if off > worst[0]:
                        worst = (off, "%s, %d particles, %.2f of its longest step" % (name, n, part))
    report.check(
        faults == 0,
        "the places of the pairs: %d cells gone through place by place, %d faults (a place outside its cell or twice in a round, a pair not of its groups, a pair that had met, or a third round that takes more of the one particle of a pair of the second round than of the other)"
        % (cases, faults),
    )
    report.check(
        worst[0] <= 0.0,
        "the collisions of a cell over its steps are what Eq. (29) asks, to what a cell may be owed"
        + ("" if worst[0] <= 0.0 else " (off by %.2f in %s)" % worst),
    )
    large = [case for case in lost_in if case[1] >= 50 and case[2] < 0.99]
    report.check(
        not large,
        "a cell of 50 particles or more makes every collision below its longest step (%d smaller cells or cells at their longest step could not: %s)"
        % (len(lost_in), ", ".join(sorted({"%s of %d" % (c[0], c[1]) for c in lost_in})) or "none"),
    )


# ------------------------------------------------- flight and the ends


def _even(counts, layers):
    """How far the particles of the layers are from even, in the scatter
    that an even gas has (about one, and seldom over two)."""
    of_layers = [0] * layers
    for cell, count in enumerate(counts):
        of_layers[cell % layers] += count
    mean = sum(of_layers) / layers
    chi = sum((c - mean) ** 2 / mean for c in of_layers)
    return (chi - (layers - 1)) / math.sqrt(2.0 * (layers - 1))


def check_flight(make, report, particles):
    layers = 20
    per_cell = 100
    copies = max(1, particles // (layers * per_cell))

    # No ends.
    gap = flow.gas_of_two_temperatures(copies, layers, per_cell, 0.3)
    backend = make(gap.particles)
    f = Flow(backend, gap, "bird-cells", seed=11)
    report.check(backend.in_their_cells(), "at the start every particle lies in the stretch of its cell")
    before = totals(backend.sums())
    for step in range(1, 21):
        backend.move(step)
    after = totals(backend.sums())
    kept = max(abs(a - b) for a, b in zip(before["velocity"], after["velocity"])) < 1e-12 and abs(after["energy"] / before["energy"] - 1.0) < 1e-12
    report.check(
        backend.in_their_cells() and after["particles"] == gap.particles and kept,
        "with no ends, 20 flights keep every particle in its cell and lose none, with the momentum and the energy kept",
    )
    off = _even(backend.counts(), layers)
    report.check(abs(off) < 5.0, "with no ends the gas stays even (%+.1f scatters)" % off)
    del f

    # Two walls at the temperature of the gas.
    scatter = math.sqrt(2.0 / gap.particles)
    gap = flow.gas_at_rest(copies, layers, per_cell, 0.3, (DIFFUSE, 0.0, 1.0), (DIFFUSE, 0.0, 1.0))
    f = Flow(backend, gap, "bird-cells", seed=12)
    for step in range(1, 201):
        backend.move(step)
    sums = backend.sums()
    n = sum(row[0] for row in sums)
    along = sum(row[4] for row in sums) / n
    across = 0.5 * sum(row[5] for row in sums) / n
    off = _even(backend.counts(), layers)
    report.check(
        abs(along - 1.0) < 5.0 * scatter and abs(across - 1.0) < 5.0 * scatter and abs(off) < 5.0 and backend.in_their_cells(),
        "between two walls at its temperature, with no collisions, the gas of 200 flights is at the temperature %.5f across the gap and %.5f along the walls (one, within %.5f), and even (%+.1f scatters)"
        % (along, across, 5.0 * scatter, off),
    )
    del f

    # One sliding wall, and a mirror. With no collisions a particle has
    # the velocity of the wall once it has met it, and what has not met it
    # yet is known: a particle that began at the height x with the speed v
    # towards the wall meets it within the time t if x < v t, and one that
    # began away from it if 2 L - x < v t, by way of the mirror.
    gap = flow.gas_at_rest(copies, layers, per_cell, 0.3, (DIFFUSE, 0.5, 1.0), (SPECULAR, 0.0, 1.0))
    f = Flow(backend, gap, "bird-cells", seed=13)
    flights = 400
    for step in range(1, flights + 1):
        backend.move(step)
    reach = flights * gap.time_step / gap.length
    met = 0.0
    points = 20000
    for i in range(points):
        v = (i + 0.5) * 10.0 / points
        weight = math.exp(-0.5 * v * v) / math.sqrt(2.0 * math.pi) * 10.0 / points
        met += weight * (min(1.0, v * reach) + min(1.0, max(0.0, v * reach - 1.0)))
    sums = backend.sums()
    whole = totals(sums)
    expected = 0.5 * met
    report.check(
        abs(whole["velocity"][1] - expected) < 5.0 / math.sqrt(gap.particles) and backend.in_their_cells(),
        "over a wall that slides at 0.5, with a mirror at the far end and no collisions, the gas of %d flights has the velocity %.5f, against %.5f for the particles that have met the wall by then"
        % (flights, whole["velocity"][1], expected),
    )
    del f


# ------------------------------------------------------- the collisions


def check_what_is_kept(make, report):
    worst = (0.0, "")
    for copies, per_cell in ((40, 60), (1, 4000)):
        gap = flow.sheared_gas(copies, per_cell, 0.3)
        backend = make(gap.particles)
        for name, how in EVERY:
            f = Flow(backend, gap, name, seed=5, how=how)
            for _ in range(3):
                f.steps += 1
                backend.move(f.steps)
                before = totals(backend.sums())
                f.scheme.collide(f.steps)
                after = totals(backend.sums())
                off = max(
                    [abs(a - b) for a, b in zip(before["velocity"], after["velocity"])]
                    + [abs(after["energy"] / before["energy"] - 1.0)]
                )
                if off > worst[0]:
                    worst = (off, "%s%s, cells of %d" % (name, _said(how), per_cell))
        del backend
    report.check(worst[0] < 1e-12, "the collisions of every contestant keep the momentum and the energy of a flow (the worst is off by %.1e)" % worst[0])


def check_the_same_gas(
    make, report, gaps=None, ways=WAYS_OF_THE_BATCHES, by=("packed", "cells"),
    names=("nanbu", "nanbu-16", "hdsmc-2", "hdsmc-3", "stages-2", "stages-3"),
):
    gaps = gaps or [flow.sheared_gas(copies, per_cell, 0.3) for copies, per_cell in ((60, 40), (2, 3000))]
    for gap in gaps:
        per_cell = gap.per_cell
        said = "" if gap.gas.name == "Maxwell molecules" else " of " + gap.gas.name
        backend = make(gap.particles)
        f = Flow(backend, gap, "bird-cells", seed=21)
        for _ in range(3):
            f.step()
        backend.move(4)
        start = backend.copy()
        f.scheme.collide(4)
        reference = backend.copy()
        pairs = f.scheme.pairs
        same = True
        batches = []
        for way in ways:
            backend.put_back(start)
            scheme = BirdInAFlow(backend, 1, batches=way)
            scheme.collide(4)
            same = same and backend.same_as(reference) and backend.nothing_is_held()
            batches.append(len(scheme.last_batches))
        report.check(
            same,
            "Bird's scheme in batches, in cells of about %d particles of a flow%s: the gas of one thread to a cell, bit for bit, in all %d ways (%d pairs in %s batches)"
            % (per_cell, said, len(ways), pairs, "/".join(str(b) for b in batches)),
        )
        for name in names:
            order, parts = what_it_is(name)
            f = Flow(backend, gap, name, seed=22, how="slots")
            for _ in range(3):
                f.step()
            backend.move(4)
            start = backend.copy()
            f.scheme.collide(4)
            reference = backend.copy()
            same = not backend.same_as(start)
            unlike = []
            for other in by:
                backend.put_back(start)
                rounds_in_a_way(backend, 1, 22, order, parts, other, gap.gas).collide(4)
                if not backend.same_as(reference):
                    same = False
                    unlike.append("%s in %d particles" % (other, backend.changed_since(reference)))
            if by == ("packed", "cells"):
                others = "packed and cell by cell"
            elif by == ("packed", "tested", "cells"):
                others = "packed, tested first and cell by cell"
            else:
                others = ", ".join(by)
            report.check(
                same,
                "%s in cells of about %d particles%s: by slots, %s, the same gas bit for bit%s"
                % (name, per_cell, said, others, " (unlike by " + ", by ".join(unlike) + ")" if unlike else ""),
            )
        del backend


def check_what_a_step_leaves(make, report, particles, steps=3, zeta=0.3, gas=None):
    """A gas hotter along x, with no ends: its stress is taken away by its
    collisions alone, and after `steps` steps what is left is what the
    scheme of each contestant leaves, Eq. (34), to the scatter of the gas.
    In cells of a hundred particles the cells differ in what they hold by
    a tenth, and the schemes are right to a part in a hundred."""
    layers = 20
    for per_cell, some in ((particles // layers, EVERY), (100, [e for e in EVERY if e[1] != "slots"])):
        copies = max(1, particles // (layers * per_cell))
        gap = flow.gas_of_two_temperatures(copies, layers, per_cell, zeta, gas=gas)
        said = "" if gap.gas.name == "Maxwell molecules" else gap.gas.name + ", "
        backend = make(gap.particles)
        scatter = 3.0 / math.sqrt(gap.particles)
        allowed = 4.0 * scatter + (3.0 / per_cell if per_cell < 1000 else 0.0)
        for name, how in some:
            if name == "bird-cells" and per_cell > 300000:
                continue
            f = Flow(backend, gap, name, seed=31, how=how)
            start = totals(backend.sums())["anisotropy"]
            for _ in range(steps):
                f.step()
            left = totals(backend.sums())["anisotropy"] / start
            expected = flow.left_of(name, gap.time_step, 1.0 / gap.gas.time_of_the_stress) ** steps
            counted = f.counted()
            report.check(
                abs(left - expected) < allowed,
                "%s%s%s, cells of %d: after %d steps %.6f of the stress is left, against %.6f (%+.1f scatters of %.1e); %.0f collisions never made"
                % (said, name, _said(how), per_cell, steps, left, expected, (left - expected) / scatter, scatter, counted["not_made"]),
            )
        del backend


def check_the_viscosity(make, report, particles, zeta=0.3, names=("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"), gas=None, allowed=0.003):
    """The shear wave of the solver's Test 5, for each contestant: the
    viscosity over that of the theory, against what the step of the
    contestant gives the gas. One run of the solver, of 250 000 particles,
    has a scatter of 0.015 in it."""
    per_cell = 500
    copies = max(1, particles // (500 * per_cell))
    gap = flow.shear_wave(copies, per_cell, zeta, gas=gas)
    said = "" if gap.gas.name == "Maxwell molecules" else " of " + gap.gas.name
    backend = make(gap.particles)
    scatter = 0.015 * math.sqrt(250000.0 / gap.particles)
    for name in names:
        f = Flow(backend, gap, name, seed=41, how="cells" if not name.startswith("bird") else None)
        wave = flow.Wave(gap, flow.height_of_the_wave(backend.sums(), gap))
        for step in range(1, wave.steps + 1):
            f.step()
            if step % wave.every == 0:
                wave.look(step, flow.height_of_the_wave(backend.sums(), gap))
        found = wave.viscosity()
        expected = flow.viscosity_of_a_wave_by_the_step(name, gap)
        report.check(
            abs(found - expected) < 4.0 * scatter + allowed,
            "the shear wave%s, %s at the step %.1f: a viscosity of %.4f of the theory's, against %.4f by its step (%+.1f scatters of %.4f)"
            % (said, name, zeta, found, expected, (found - expected) / scatter, scatter),
        )
    del backend


def all_flow_checks(make, particles, say=print, particles_of_the_wave=None):
    """Every check of a flow. `make(particles)` gives a backend; the plans
    are checked on the laptop's kernels wherever this is run."""
    from flow_backends import FlowCpu

    report = Report(say)
    check_the_plans(FlowCpu(16), report)
    check_flight(make, report, min(particles, 2000000))
    check_what_is_kept(make, report)
    check_the_same_gas(make, report)
    check_what_a_step_leaves(make, report, particles)
    if particles_of_the_wave:
        check_the_viscosity(make, report, particles_of_the_wave)
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2000000
    wave = int(float(sys.argv[2])) if len(sys.argv) > 2 else 0
    result = all_flow_checks(FlowCpu, count, particles_of_the_wave=wave)
    print("%d checks, %d failed" % (len(result.lines), result.failed))
    sys.exit(1 if result.failed else 0)
