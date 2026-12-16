"""The checks that come before any timing.

A time is worth nothing if the gas is wrong, so every claim that the
experiment rests on is checked here, on whichever backend is given:

  * the random numbers are those of the published generator;
  * the random order of a cell is one to one, and puts every particle, and
    every pair of particles, in every place as often as any other;
  * every contestant keeps the momentum and the energy of the gas;
  * Bird's scheme in batches leaves the very gas of Bird's scheme with its
    pairs one after another, to the last bit, however the batches are made;
  * the collision that is written out for speed is that of any gas;
  * the dial of the cost of a collision does not change the collision;
  * Bird's scheme leaves of the stress and of the heat flux what the
    Boltzmann equation leaves (and in small cells what Bird's scheme is
    known to leave there), and H-DSMC of each order what Eq. (34) of the
    article says a step of that order leaves;
  * the layout of a step pairs no two particles that have met, and gives
    every group its share (this one needs no backend).

Run as `python3 checks.py [particles]` for the laptop. The same function is
called on the graphics processor before its timings.
"""

import math
import sys

from backends import bits_for
from layout import RATES, Layout, Stages, left_by_a_step, looked_through
from schemes import WAYS_OF_THE_BATCHES, contestant

# Philox 4x32 with ten rounds: counter, key, and what it is to give, from
# the known answers of the Random123 library.
KNOWN_ANSWERS = (
    ((0, 0, 0, 0), (0, 0), (0x6627E8D5, 0xE169C58D, 0xBC57AC4C, 0x9B00DBD8)),
    (
        (0xFFFFFFFF, 0xFFFFFFFF, 0xFFFFFFFF, 0xFFFFFFFF),
        (0xFFFFFFFF, 0xFFFFFFFF),
        (0x408F276D, 0x41C83B0E, 0xA20BC7C6, 0x6D5451FD),
    ),
    (
        (0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344),
        (0xA4093822, 0x299F31D0),
        (0xD16CFE09, 0x94FDCCEB, 0x5001E420, 0x24126EA1),
    ),
)


class Report:
    def __init__(self, say=print):
        self.lines = []
        self.failed = 0
        self.say = say

    def check(self, passed, what):
        self.failed += 0 if passed else 1
        line = ("ok    " if passed else "FAILED ") + what
        self.lines.append(line)
        self.say(line)


def check_the_layout(report):
    """The layout of a step, gone through place by place in small cells,
    and what it leaves on average over many steps in cells of every size,
    against Eq. (34)."""
    faults = 0
    worst = 0.0
    sums = 0.0
    cases = 0
    off = {"small": 0.0, "large": 0.0}
    for kind, order in [(Layout, order) for order in range(1, 6)] + [(Stages, 2), (Stages, 3)]:
        for zeta in (2.0 / (order + 1), 1.0 / (order + 1), 0.3 if order < 5 else 0.25, 0.1, 0.037):
            for particles in (100, 1000, 20000, 10**6, 10**9):
                layout = kind(order, zeta, particles, 7)
                steps = 2000 if particles <= 1000 else 300
                looked_at = 0 if particles > 20000 else (40 if particles == 20000 else 200)
                left = [0] * (order + 1)
                mean = [0.0] * len(RATES)
                for step in range(steps):
                    rounds = layout.step()
                    mean = [m + l / steps for m, l in zip(mean, layout.leaves)]
                    if step < looked_at:
                        looked = looked_through(rounds, particles)
                        faults += looked["kin"] + looked["wrong"]
                        left = [a + b for a, b in zip(left, looked["left"])]
                        sums = max(sums, max(abs(a - b) for a, b in zip(looked["leaves"], layout.leaves)))
                if looked_at:
                    worst = max(worst, max(abs(l / looked_at - particles * a) for l, a in zip(left, layout.shares)))
                gap = max(abs(m / left_by_a_step(order, zeta, rate) - 1.0) for m, rate in zip(mean, RATES))
                # The stages have up to six kinds of pair in a round, each made
                # in whole families, so they are off by more in a cell of 20 000.
                size = "small" if particles <= (20000 if kind is Stages else 1000) else "large"
                off[size] = max(off[size], gap)
                cases += 1
    report.check(faults == 0, "layout: no pair of particles that had met, in %d cases (faults %d)" % (cases, faults))
    report.check(worst < 1.0, "layout: every group within %.3f of a particle of its share, on average" % worst)
    report.check(sums < 1e-11, "layout: what it says a step leaves is what its places leave (%.1e apart)" % sums)
    report.check(
        off["large"] < 1e-5,
        "layout: over many steps, cells of 20 000 and more (of the stages, a million and more) leave what Eq. (34) says, to %.1e of it" % off["large"],
    )
    report.check(
        off["small"] < 2e-4,
        "layout: over many steps, smaller cells leave what Eq. (34) says, to %.1e of it" % off["small"],
    )


def check_the_random_numbers(backend, report):
    for counter, key, answer in KNOWN_ANSWERS:
        got = tuple(backend.philox(counter, key))
        report.check(got == answer, "random numbers: known answer " + " ".join("%08x" % x for x in answer))


def check_the_order(backend, report):
    for particles in (2, 3, 5, 16, 100, 1000, 65536, 1000003):
        order = backend.order(particles, 0x1234ABCD + particles)
        if hasattr(order, "get"):
            order = order.get().tolist()
        report.check(sorted(order) == list(range(particles)), "order: one to one for %d particles" % particles)

    # Over many orders, every pair of particles, and every three, is to be
    # in given places as often as any other. The cell of 100 is the
    # smallest of the experiment.
    cases = (
        (5, 3000000, (0, 1, 2), 0),
        (16, 3000000, (0, 1, 2), 0),
        (30, 3000000, (3, 17, 4), 0),
        (100, 20000000, (0, 1, 2), 0),
        (100, 20000000, (3, 50, 99), 1),
        (1000, 20000000, (0, 1, 2), 1),
        (1000, 20000000, (7, 600, 2), 1),
        (65536, 20000000, (0, 1, 2), 2),
        (65536, 20000000, (0, 1, 2), 3),
        (1000000, 20000000, (0, 524288, 2), 2),
        (100000000, 20000000, (0, 1, 2), 2),
        (100000000, 20000000, (0, 1, 2), 3),
        (1000000000, 20000000, (0, 1, 2), 2),
        (1000000000, 20000000, (5, 32768, 2), 3),
    )
    for particles, samples, places, how in cases:
        counts = backend.orders(samples, particles, places, how)
        if how == 0:
            kinds = particles * (particles - 1) * (particles - 2)
        elif how == 1:
            kinds = particles * (particles - 1)
        else:
            kinds = 4096
        expected = samples / kinds
        chi = sum((c - expected) ** 2 / expected for c in counts) + expected * (kinds - len(counts))
        what = ("each three", "each pair", "each pair of sixty-fourths of the cell", "each pair of lowest bits")[how]
        report.check(
            len(counts) <= kinds and _fair(chi, kinds - 1),
            "order: places %s of %d particles hold %s as often (%+.1f deviations of chi-square, %d kinds)"
            % (places[: 3 if how == 0 else 2], particles, what, (chi - (kinds - 1)) / math.sqrt(2.0 * (kinds - 1)), kinds),
        )

    # One order of a large cell: its neighbouring places.
    particles = 2000000
    order = backend.order(particles, 99)
    if hasattr(order, "get"):
        order = order.get().tolist()
    tally = [0] * 4096
    for i in range(0, particles, 2):
        tally[(order[i] * 64 // particles) * 64 + order[i + 1] * 64 // particles] += 1
    expected = particles / 2 / 4096
    chi = sum((c - expected) ** 2 / expected for c in tally)
    report.check(
        _fair(chi, 4095),
        "order: the neighbouring places of one order of %d hold each pair of sixty-fourths as often (%+.1f deviations)"
        % (particles, (chi - 4095) / math.sqrt(8190.0)),
    )


def _fair(chi, freedom):
    """Whether a chi-square is within four of its standard deviations."""
    return abs(chi - freedom) < 4.0 * math.sqrt(2.0 * freedom)


def check_bird_in_batches(backend, report):
    """The same pairs, one after another and in batches: the same bits."""
    total = backend.particles
    for cells, cost in ((1, 1), (1, 3), (total // 100, 1), (total // 1000, 2)):
        per_cell = total // cells
        backend.start(11)
        one_after_another = contestant("bird-cells", backend, cells, per_cell, 0.5, cost, 3)
        one_after_another.prepare(3)
        for step in range(3):
            one_after_another.step(step)
        reference = backend.copy()
        for way in WAYS_OF_THE_BATCHES:
            backend.start(11)
            in_batches = contestant("bird-batches", backend, cells, per_cell, 0.5, cost, 3, batches=way)
            in_batches.prepare(3)
            for step in range(3):
                in_batches.step(step)
            same = backend.same_as(reference)
            let_go = backend.nothing_is_held()
            report.check(
                same and let_go,
                "Bird in batches: the same bits as one pair after another (%d cells, cost %d, sift %s, blind %d, gather %s; %d batches)"
                % (cells, cost, way[0], way[1], way[2], len(in_batches.last_batches)),
            )


def check_what_is_kept(backend, report):
    total = backend.particles
    for name in ("bird-cells", "bird-batches", "nanbu", "nanbu-16", "hdsmc-2", "hdsmc-3", "hdsmc-4", "hdsmc-5", "stages-2", "stages-3"):
        zeta = 0.3
        for cells, cost in ((1, 1), (total // 100, 1), (1, 5)):
            per_cell = total // cells
            backend.start(21)
            before = backend.measure()
            scheme = contestant(name, backend, cells, per_cell, zeta, cost, 4)
            scheme.prepare(3)
            for step in range(3):
                scheme.step(step)
            after = backend.measure()
            drift = max(abs(a - b) for a, b in zip(after["velocity"], before["velocity"]))
            energy = abs(after["energy"] / before["energy"] - 1.0)
            moved = abs(after["anisotropy"] - before["anisotropy"]) > 0.01
            report.check(
                drift < 1e-11 and energy < 1e-11 and moved,
                "%s keeps momentum (%.1e) and energy (%.1e), %d cells, cost %d" % (name, drift, energy, cells, cost),
            )


def check_the_collision(report, pairs=100000):
    """The collision written out for the gas of this experiment is the one
    that is handed the numbers of its gas, to the last digit (this is of
    the arithmetic alone, and is asked of the laptop's kernels)."""
    from backends import Cpu

    cpu = Cpu(2 * pairs)
    for cost in (1, 7):
        left = []
        for in_a_gas in (0, 1):
            cpu.start(41)
            before = bytes(cpu.velocities)
            cpu.lib.k_collide(cpu.velocities, cpu._u64(pairs), in_a_gas, cpu._u32(41), cpu._u32(0), cost)
            left.append(bytes(cpu.velocities))
        report.check(
            left[0] == left[1] and left[0] != before,
            "the collision written out for one gas and the collision of any gas leave the same digits (%d pairs, %d turn%s)"
            % (pairs, cost, "" if cost == 1 else "s"),
        )


def check_the_cost(backend, report):
    """A collision in many small turns ends where the collision in one
    does."""
    total = backend.particles
    backend.start(31)
    scheme = contestant("hdsmc-2", backend, 1, total, 0.4, 1, 6)
    scheme.prepare(1)
    scheme.step(0)
    plain = backend.measure()
    worst = 0.0
    for cost in (2, 100):
        backend.start(31)
        scheme = contestant("hdsmc-2", backend, 1, total, 0.4, cost, 6)
        scheme.prepare(1)
        scheme.step(0)
        turned = backend.measure()
        worst = max(worst, abs(turned["anisotropy"] - plain["anisotropy"]), abs(turned["fourth_moment"] - plain["fourth_moment"]))
    report.check(worst < 1e-9, "cost: a collision in small turns is the same collision (moments differ by %.1e)" % worst)


def check_what_a_step_leaves(backend, report, steps=1, seeds=4):
    """What each contestant leaves of the stress and of the heat flux after
    a step, against what it is to leave. Maxwell molecules lose the stress
    at half the rate of their collisions and the heat flux at a third."""
    total = backend.particles
    cases = [
        ("bird-batches", 0.5, 1),
        ("nanbu", 0.5, 1),
        ("nanbu-16", 0.5, 1),
        ("hdsmc-2", 0.5, 1),
        ("hdsmc-3", 0.5, 1),
        ("hdsmc-4", 0.4, 1),
        ("hdsmc-5", 1.0 / 3.0, 1),
        ("stages-2", 1.0, 1),
        ("stages-3", 1.0, 1),
        ("stages-3", 0.5, total // 1000),
        ("bird-cells", 0.5, total // 100),
        ("nanbu", 0.5, total // 100),
        ("hdsmc-2", 0.5, total // 100),
        ("hdsmc-3", 0.5, total // 100),
        ("hdsmc-3", 0.5, total // 1000),
    ]
    for name, zeta, cells in cases:
        per_cell = total // cells
        stress = heat = 0.0
        scatter_stress = scatter_heat = 0.0
        leaves = [0.0, 0.0]
        for seed in range(seeds):
            backend.start(100 + seed)
            before = backend.measure()
            scheme = contestant(name, backend, cells, per_cell, zeta, 1, 50 + seed)
            scheme.prepare(steps)
            for step in range(steps):
                scheme.step(step)
            after = backend.measure()
            if hasattr(scheme, "leaves"):
                for r in range(2):
                    leaves[r] += math.prod(l[r] for l in scheme.leaves[:steps]) / seeds
            stress += after["anisotropy"] / before["anisotropy"] / seeds
            heat += after["heat_flux"] / before["heat_flux"] / seeds
            scatter_stress += (after["scatter_of_the_anisotropy"] / before["anisotropy"]) ** 2
            scatter_heat += (after["scatter_of_the_heat_flux"] / before["heat_flux"]) ** 2
        # The gas before and the gas after share their particles, so this
        # scatter is an upper bound of the scatter of the ratio.
        scatter_stress = math.sqrt(2.0 * scatter_stress) / seeds
        scatter_heat = math.sqrt(2.0 * scatter_heat) / seeds
        allowed = 0.0
        if name.startswith("bird"):
            # In a cell of n particles Bird's scheme is off the Boltzmann
            # equation by about 1/n, since the pairs of a step are not of
            # independent particles: a pair may have met already in the
            # step. For the stress what it leaves is known. The momentum of
            # a cell is kept, so the stress of its mean velocity, 1/n of the
            # whole on average, is kept too; a collision takes 1/(n - 1) of
            # the rest. The heat flux is allowed 2/n.
            pairs = int(0.5 * zeta * per_cell) * steps
            of_the_cell = (1.0 - 1.0 / per_cell) * (1.0 - 1.0 / (per_cell - 1)) ** pairs + 1.0 / per_cell
            expected = (of_the_cell, math.exp(-zeta * steps / 3.0))
            allowed = 2.0 / per_cell
        else:
            # What Eq. (34) says the scheme leaves. The steps of the last
            # seed are within a pair or two of every cell of it, which in
            # cells of 100 is more than the scatter, so the measure is held
            # against what the layouts of the seeds leave.
            expected = leaves
        off_stress = (stress - expected[0]) / scatter_stress
        off_heat = (heat - expected[1]) / scatter_heat
        report.check(
            abs(off_stress) < 3.0 and abs(heat - expected[1]) < 3.0 * scatter_heat + allowed,
            "%s, zeta %.3f, %d cells: stress left %.6f against %.6f (%+.1f scatters of %.1e), heat flux %.6f against %.6f (%+.1f)"
            % (name, zeta, cells, stress, expected[0], off_stress, scatter_stress, heat, expected[1], off_heat),
        )


def all_checks(make_backend, particles, say=print, seeds=4):
    """Every check. `make_backend(particles)` gives a backend."""
    report = Report(say)
    check_the_layout(report)
    check_the_collision(report)
    small = make_backend(200000)
    check_the_random_numbers(small, report)
    check_the_order(small, report)
    check_bird_in_batches(small, report)
    check_what_is_kept(small, report)
    check_the_cost(small, report)
    del small
    large = make_backend(particles)
    check_what_a_step_leaves(large, report, seeds=seeds)
    return report


if __name__ == "__main__":
    from backends import Cpu

    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 2000000
    result = all_checks(Cpu, count)
    print("%d checks, %d failed" % (len(result.lines), result.failed))
    sys.exit(1 if result.failed else 0)
