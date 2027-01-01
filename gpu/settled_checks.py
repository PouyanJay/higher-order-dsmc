"""The checks of a cell that begins settled (flow_kernels.h, settle_a_cell).

A cell of a flow is owed, from step to step, the parts of pairs that it
could not make in whole numbers. As it began in every run of the paper it
is owed a random part of each thing at its start. In a cell of fewer than
about a hundred particles that is not what it stands owed once it has made
some steps, and its first step makes too few pairs of the groups 0 and 2
of the third round; it makes them up in the steps after. With `SETTLED`
the cell makes its plan 64 times over without its gas before its first
step. Here it is checked, on the laptop's kernels, that:

  * a cell as it began makes too few of those pairs in its first step, by
    what is written in flow_kernels.h, and what it is to from the third
    step on, with nothing never made;
  * a cell that begins settled makes in its first step what it is to of
    every round, and nothing of its settling is counted;
  * the switch off leaves what a cell is owed at its start as it was, and
    a cell with fewer than two particles waits to settle until it has two;
  * with the switch on the rounds by slots, packed and cell by cell leave
    the same gas, to the last bit, and so do the two ways of Bird's scheme;
  * in a gas of two temperatures that flies, in cells of 50 particles, the
    third order leaves of the stress less as it begins settled than as it
    began, by about a half of a part in a hundred.

These are not among the checks that come before a run on a card
(flow_checks.py and the others): no run of the paper began settled.

Run as `python3 settled_checks.py [particles]` for the laptop.
"""

import ctypes
import math
import sys

import flow
from checks import Report
from flow import Flow, numbers_of_a_scheme, totals
from flow_backends import KEPT, FlowCpu

CELLS = 200000
# The pairs of a round, in collisions: a family of the second round of the
# third order is two, and the kernels write its collisions down.
EACH = (1.0, 2.0, 1.0, 1.0)
ROUNDS = ("the first round", "the second round", "the groups 0 and 2 of the third", "the group 1 of the third")


class _Cells:
    """Many cells of `n` particles each, at one collision fraction, with
    the plans of the kernels themselves."""

    def __init__(self, lib, name, n, zeta, settled, cells=CELLS, key=(11, 12)):
        self.lib, self.n, self.cells = lib, n, cells
        self.per_cell, self.fraction = n - 1, zeta
        self.shape, self.layers, self.start, self.width, self.length, self.averaged = 0, 1, 0.0, 1.0, 1.0, 0
        before = flow.SETTLED_START
        flow.SETTLED_START = settled
        numbers = numbers_of_a_scheme(name, self)
        flow.SETTLED_START = before
        self.scheme = (ctypes.c_double * len(numbers))(*numbers)
        self.kept = (ctypes.c_double * (KEPT * cells))()
        self.made = (ctypes.c_uint32 * (4 * cells))()
        self.starts = (ctypes.c_uint32 * (cells + 1))(*range(0, n * (cells + 1), n))
        lib.k_flow_owed(self.kept, ctypes.c_uint64(cells), self.scheme, ctypes.c_uint32(key[0]), ctypes.c_uint32(key[1]))
        wanted = (ctypes.c_double * 4)()
        lib.k_flow_wanted(ctypes.c_uint64(n), self.scheme, (ctypes.c_double * KEPT)(), wanted)
        self.wanted = [w * (e if name.startswith("hdsmc-3") else 1.0) for w, e in zip(wanted, EACH)]

    def hold(self, n):
        self.starts = (ctypes.c_uint32 * (self.cells + 1))(*[n * t for t in range(self.cells + 1)])

    def step(self):
        """One plan of every cell: the mean collisions of each round."""
        self.lib.k_flow_plan(self.starts, self.kept, self.made, ctypes.c_uint64(self.cells), self.scheme)
        made = self.made
        sums = [sum(made[k::4]) for k in range(4)]
        # As the kernels write it down: the collisions of the second
        # round, and in the last place those of the whole third round.
        return [sums[0] / self.cells, sums[1] / self.cells, sums[2] / self.cells, (sums[3] - sums[2]) / self.cells]

    def owed(self, k):
        return sum(self.kept[k::KEPT]) / self.cells

    def kept_in_all(self, column):
        return sum(self.kept[column::KEPT])


def check_the_first_step(lib, report):
    """The plans of many cells of one number, as they began and settled."""
    scatter = 4.0 / math.sqrt(CELLS)
    for n, zeta in ((20, 0.3), (42, 0.3), (50, 0.4), (100, 0.3), (500, 0.3)):
        began, settled = _Cells(lib, "hdsmc-3", n, zeta, False), _Cells(lib, "hdsmc-3", n, zeta, True)
        wanted = began.wanted
        nothing = all(settled.kept_in_all(c) == 0.0 for c in (4, 5, 6))
        first = [began.step(), settled.step()]
        counted = settled.kept_in_all(6) / CELLS
        later = [[0.0] * 4, [0.0] * 4]
        for _ in range(2):
            began.step(), settled.step()
        for _ in range(20):
            for which, cells in enumerate((began, settled)):
                later[which] = [a + b / 20 for a, b in zip(later[which], cells.step())]
        said = "cells of %d at the step %.1f" % (n, zeta)
        report.check(
            all(abs(first[1][k] - wanted[k]) < scatter + 0.004 * wanted[k] for k in range(4)),
            "%s, settled: the first step makes %s collisions of its rounds, of the %s that it is to"
            % (said, ", ".join("%.4f" % x for x in first[1]), ", ".join("%.4f" % x for x in wanted)),
        )
        report.check(
            all(abs(later[w][k] - wanted[k]) < scatter + 0.004 * wanted[k] for w in (0, 1) for k in range(4))
            and began.kept_in_all(4) == 0.0 and settled.kept_in_all(4) == 0.0,
            "%s: from the third step on both make what they are to (%s as they began, %s settled), and nothing is never made"
            % (said, ", ".join("%.4f" % x for x in later[0]), ", ".join("%.4f" % x for x in later[1])),
        )
        report.check(
            nothing and abs(counted - sum(first[1])) < 1e-9,
            "%s, settled: nothing of the settling is counted (%.4f collisions a cell counted after the first step, which made %.4f)"
            % (said, counted, sum(first[1])),
        )
        short = first[0][2] / wanted[2]
        if n == 50:
            report.check(
                abs(first[0][2] - 0.711) < 0.005 and abs(wanted[2] - 1.0667) < 1e-4 and abs(settled.owed(2) - 0.86) < 0.02,
                "%s, as they began: the first step pairs %.4f of the groups 0 and 2, of the %.4f that it is to (flow_kernels.h has 0.71 of 1.07), and a settled cell stands owed %.3f of a pair of them (0.86 there)"
                % (said, first[0][2], wanted[2], settled.owed(2)),
            )
        elif n < 100:
            report.check(
                short < 0.9,
                "%s, as they began: the first step pairs %.4f of the groups 0 and 2, %.2f of what it is to"
                % (said, first[0][2], short),
            )
        else:
            report.check(
                short > (0.97 if n == 100 else 0.995),
                "%s, as they began: the first step pairs %.4f of the groups 0 and 2, %.3f of what it is to: these cells had no need of it"
                % (said, first[0][2], short),
            )
    for name in ("bird-cells", "nanbu", "hdsmc-2", "stages-3"):
        cells = _Cells(lib, name, 50, 0.4, True)
        first = cells.step()
        report.check(
            all(abs(first[k] - cells.wanted[k]) < scatter + 0.004 * cells.wanted[k] for k in ((0,) if name == "bird-cells" else (0, 1)))
            and cells.kept_in_all(4) == 0.0,
            "%s, cells of 50 at the step 0.4, settled: the first step makes %.4f and %.4f of the %.4f and %.4f that it is to"
            % (name, first[0], first[1], cells.wanted[0], cells.wanted[1]),
        )


def check_the_mark(lib, report):
    """What a cell is owed at its start, and a cell that waits."""
    began, settled = _Cells(lib, "hdsmc-3", 50, 0.4, False, cells=5000), _Cells(lib, "hdsmc-3", 50, 0.4, True, cells=5000)
    same = all(
        (0.0 <= began.kept[i] < 1.0 if i % KEPT < 4 else True)
        and (settled.kept[i] == -1.0 - began.kept[i] if i % KEPT == 0 else settled.kept[i] == began.kept[i])
        for i in range(KEPT * 5000)
    )
    report.check(
        same,
        "the switch off leaves what a cell is owed at its start a random part of each thing, and on it marks the cell by -1 less that of its first round, and changes nothing else",
    )
    held = list(settled.kept)
    for n in (0, 1):
        settled.hold(n)
        made = settled.step()
    waits = list(settled.kept) == held and made == [0.0] * 4
    settled.hold(50)
    settled.step()
    report.check(
        waits and all(settled.kept[i] >= 0.0 for i in range(0, KEPT * 5000, KEPT)),
        "a cell that holds no particle or one waits, with nothing changed, and settles at the first step that it holds two or more",
    )


def check_the_same_gas(report):
    """With the switch on, the ways of making the rounds leave one gas."""
    before = flow.SETTLED_START
    flow.SETTLED_START = True
    gap = flow.sheared_gas(4, 50, 0.3)
    backend = FlowCpu(gap.particles)
    for names in ((("hdsmc-3", "slots"), ("hdsmc-3", "packed"), ("hdsmc-3", "cells")), (("hdsmc-3-4", "slots"), ("hdsmc-3-4", "cells")), (("bird-cells", None), ("bird-batches", None))):
        copies = []
        for name, how in names:
            f = Flow(backend, gap, name, seed=17, how=how)
            for _ in range(8):
                f.step()
            copies.append(backend.copy())
        report.check(
            all(c[0] == copies[0][0] and c[1] == copies[0][1] and c[2] == copies[0][2] for c in copies),
            "settled, a sheared gas in cells of 50: %s leave the same gas after 8 steps, to the last bit"
            % " and ".join(name + (" by " + how if how else "") for name, how in names),
        )
    flow.SETTLED_START = before
    del backend


def check_the_stress(report, particles, steps=5, zeta=0.4, per_cell=50, seeds=8):
    """A gas hotter along x that flies, so that its cells do not hold the
    same particles from step to step: what is left of its stress after
    `steps` steps, as its cells began and settled, from the same gas. Of
    two million particles at the least: with fewer the scatter of the gas
    is as large as what is looked for."""
    # This regression specifically measures the historical one-part schedule
    # of Supplement S9. Changing its partition would change the quantity tested.
    # Confine that fixture to this diagnostic, never a production Flow backend.
    class HistoricalStressFixture(FlowCpu):
        def required_parts(self):
            return 1

    layers = 200
    copies = max(1, max(particles, 2000000) // (layers * per_cell))
    gap = flow.gas_of_two_temperatures(copies, layers, per_cell, zeta)
    backend = HistoricalStressFixture(gap.particles)
    before = flow.SETTLED_START
    left = {}
    for name, settled in (("bird-batches", False), ("hdsmc-3", False), ("hdsmc-3", True)):
        flow.SETTLED_START = settled
        for seed in range(1, seeds + 1):
            f = Flow(backend, gap, name, seed=seed, how=None if name[0] == "b" else "cells")
            start = totals(backend.sums())["anisotropy"]
            for _ in range(steps):
                f.step()
            left.setdefault((name, settled), []).append(totals(backend.sums())["anisotropy"] / start)
    flow.SETTLED_START = before
    del backend
    mean = {key: sum(values) / seeds for key, values in left.items()}
    apart = [b - s for b, s in zip(left[("hdsmc-3", False)], left[("hdsmc-3", True)])]
    by = sum(apart) / seeds
    scatter = math.sqrt(sum((a - by) ** 2 for a in apart) / (seeds - 1) / seeds)
    expected = flow.left_of("hdsmc-3", gap.time_step, 1.0 / gap.gas.time_of_the_stress) ** steps
    report.check(
        by > 3.0 * scatter and 0.0025 < by / expected < 0.010,
        "a gas of two temperatures that flies, %d particles in cells of %d at the step %.1f, %d seeds: after %d steps the third order leaves %.5f of the stress as its cells began and %.5f settled, %.2f parts in a hundred less (scatter %.2f), where its step is to leave %.5f in a cell of many particles; Bird's scheme leaves %.5f"
        % (gap.particles, per_cell, zeta, seeds, steps, mean[("hdsmc-3", False)], mean[("hdsmc-3", True)],
           100.0 * by / expected, 100.0 * scatter / expected, expected, mean[("bird-batches", False)]),
    )


def all_settled_checks(particles, say=print):
    report = Report(say)
    lib = FlowCpu(16).lib
    check_the_first_step(lib, report)
    check_the_mark(lib, report)
    check_the_same_gas(report)
    check_the_stress(report, particles)
    return report


if __name__ == "__main__":
    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4000000
    result = all_settled_checks(count)
    print("%d checks, %d failed" % (len(result.lines), result.failed))
    sys.exit(1 if result.failed else 0)
