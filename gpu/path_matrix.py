"""The matrix of runs of a gas whose collisions are followed along their
path (kernels.h, gases.py): atoms of argon at about 300 kelvin that pull
and push each other by the force of Lennard-Jones.

The first matrix made a collision costly by turning its relative velocity
in ten thousand small turns, the same for every pair. Here the cost is
that of a real collision, and it is not the same for every pair. The gas
is the sheared gas of the first matrix, 200 cells across its gap, and the
shear wave, for its viscosity:

  P1, size:    cells of 500 particles, a hundred thousand particles to a
               hundred million;
  P2, cells:   ten million particles and one million, in cells of 50 to
               50 000;
  P3, step:    Bird's scheme at steps two to thirty-two times as long,
               which it takes and the orders of H-DSMC do not, and the
               orders at the longest step each takes;
  P4, stride:  the paths in strides a quarter as long, so that a
               collision costs four times as much;
  P5, wave:    the shear wave to its end, for the viscosity that each
               contestant gives the gas, against the theory's;
  P6, parts:   a step of H-DSMC made in parts, with one flight for all of
               them, at the step 2.4 that Bird's scheme takes: each order
               with its rounds waiting for their slowest pair and with
               the slow pairs carried (flow_kernels.h), against Bird's
               scheme at the steps 1.2, 2.4 and 4.8;
  P7, parts:   the shear wave of those to its end;
  P8, force:   the contestants of P6, with every way, where the force is
               the one that quantum mechanics gives two atoms of argon
               (argon_force.py) in the place of that of Lennard-Jones.

Every block to P4 is run with the paths taken in steps of one
length of time and of one length of way; the wave says which.

The rule of the first matrix holds: a contestant is run at a step only if
the longest step of its cells is 1.2 times that step or more.

In P6 the third order makes its step in six parts of 0.4, the second in
five of 0.48 and Nanbu's scheme in three of 0.8, the fewest parts that
leave each the room of the rule; the second order and Nanbu's scheme are
run in six parts as well, for the orders at one length of part. A run
that is `waited` is given the ways of the blocks before it alone.

Bird's scheme with one thread to a cell is run in cells of 50 and of 500
particles alone. In larger cells a thread follows thousands of paths one
after another, and the rehearsal on a small card had it a hundred times
behind the batches.
"""

from flow_experiment import SIX, gap_of, longest_of, takes

TWO = ("followed", "followed-by-way")
FINE = 0.0025
LONG = (0.6, 1.2, 2.4, 4.8, 9.6)
# The step that is made in parts, and the contestants that make it so.
WHOLE = 2.4
IN_PARTS = ("nanbu-3", "hdsmc-2-5", "hdsmc-3-6")
IN_SIX_PARTS = ("nanbu-6", "hdsmc-2-6")
WAITED = ("slots", "packed", "cells", "tested")


def matrix(fewer=1, particles_of_the_wave=20000000):
    """Every run. `fewer` divides the particles, for a rehearsal on a
    small card."""
    runs = []

    def add(block, what, which, name, copies, per_cell, zeta, gas, **more):
        if copies >= fewer:
            copies //= fewer
        else:
            copies, per_cell = 1, max(50, per_cell * copies // fewer)
        run = {
            "block": block, "what": what, "flow": which, "contestant": name, "copies": copies,
            "per_cell": per_cell, "zeta": zeta, "cost": 1, "gas": gas,
        }
        run.update(more)
        if name == "bird-cells" and per_cell > 500:
            return
        gap = gap_of(run)
        run["particles"] = gap.particles
        run["cells"] = gap.cells
        run["gas_of_the_flow"] = gap.gas.name
        run["time_step"] = gap.time_step
        runs.append(run)

    for gas in TWO:
        for copies in (1, 10, 100, 1000):
            for name in SIX:
                add("P1", "timing", "shear", name, copies, 500, 0.3, gas)
        for whole, cells in ((50000, (50, 5000, 50000)), (5000, (50, 5000))):
            for per_cell in cells:
                for name in SIX:
                    add("P2", "timing", "shear", name, whole // per_cell, per_cell, 0.3, gas)
        for copies, per_cell in ((10, 500), (100, 500), (1, 50000)):
            for zeta in LONG:
                add("P3", "timing", "shear", "bird-batches", copies, per_cell, zeta, gas, long_step=True)
            for name in ("nanbu", "hdsmc-2", "hdsmc-3"):
                add("P3", "timing", "shear", name, copies, per_cell, longest_of(name), gas, long_step=True)
            for name in SIX:
                add("P4", "timing", "shear", name, copies, per_cell, 0.3, gas, stride=FINE)

    per_cell = particles_of_the_wave // 500
    for name, seeds in (("bird-batches", 2), ("hdsmc-3", 2), ("hdsmc-2", 1), ("nanbu", 1), ("nanbu-16", 1)):
        add("P5", "wave", "wave", name, 1, per_cell, 0.3, "followed", seeds=seeds)
    for name in ("bird-batches", "hdsmc-3"):
        add("P5", "wave", "wave", name, 1, per_cell, 0.3, "followed-by-way", seeds=1)
    for zeta in LONG[1:]:
        add("P5", "wave", "wave", "bird-batches", 1, per_cell, zeta, "followed", seeds=1, long_step=True)
    add("P5", "wave", "wave", "nanbu", 1, per_cell, longest_of("nanbu"), "followed", seeds=1, long_step=True)
    add("P5", "wave", "wave", "hdsmc-2", 1, per_cell, longest_of("hdsmc-2"), "followed", seeds=1, long_step=True)
    add("P5", "wave", "wave", "hdsmc-3", 1, per_cell, longest_of("hdsmc-3"), "followed", seeds=1, long_step=True)

    def both(block, what, which, name, copies, cells, zeta, **more):
        """A contestant with its rounds waiting, and with every way."""
        add(block, what, which, name, copies, cells, zeta, "followed", waited=True, ways=WAITED, **more)
        add(block, what, which, name, copies, cells, zeta, "followed", **more)

    for copies, cells in ((10, 500), (100, 500), (1000, 500), (1000, 50), (1, 50000)):
        add("P6", "timing", "shear", "bird-cells", copies, cells, WHOLE, "followed", long_step=True)
        for zeta in (1.2, 2.4, 4.8):
            add("P6", "timing", "shear", "bird-batches", copies, cells, zeta, "followed", long_step=True)
        for name in IN_PARTS:
            both("P6", "timing", "shear", name, copies, cells, WHOLE, long_step=True)
        if (copies, cells) == (100, 500):
            for name in IN_SIX_PARTS:
                both("P6", "timing", "shear", name, copies, cells, WHOLE, long_step=True)
            for name in ("nanbu", "hdsmc-2", "hdsmc-3"):
                both("P6", "timing", "shear", name, copies, cells, longest_of(name), long_step=True)
    for zeta in (1.2, 2.4):
        add("P7", "wave", "wave", "bird-batches", 1, per_cell, zeta, "followed", seeds=1, long_step=True)
    for name in IN_PARTS + IN_SIX_PARTS:
        add("P7", "wave", "wave", name, 1, per_cell, WHOLE, "followed", seeds=1, long_step=True)
    for name in ("hdsmc-2", "hdsmc-3"):
        add("P7", "wave", "wave", name, 1, per_cell, longest_of(name), "followed", seeds=1, long_step=True)
    for copies, cells in ((10, 500), (100, 500), (1000, 500)):
        for zeta in (1.2, 2.4, 4.8):
            add("P8", "timing", "shear", "bird-batches", copies, cells, zeta, "argon", long_step=True)
        for name in ("bird-cells",) + IN_PARTS:
            add("P8", "timing", "shear", name, copies, cells, WHOLE, "argon", long_step=True)
    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    return runs


if __name__ == "__main__":
    import collections

    every = matrix()
    by_block = collections.Counter((run["block"], run["what"]) for run in every)
    for (block, what), count in sorted(by_block.items()):
        sizes = sorted({run["particles"] for run in every if run["block"] == block and run["what"] == what})
        print("%s %-7s %3d runs, of %s particles" % (block, what, count, ", ".join("%.1e" % s for s in sizes)))
    print(len(every), "runs")
