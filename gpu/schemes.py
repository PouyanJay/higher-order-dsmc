"""The contestants of the experiment.

Each takes the gas of a backend through one collision step at a time. The
gas is `cells` cells of `per_cell` particles each, the particles of a cell
side by side. Nothing moves: the experiment is of the collision step alone.
In a step a particle is to collide `zeta` times on average, and `cost` is
how much work one collision is (kernels.h).

What the host does for a step, which is little, is done ahead of the steps
by `prepare`, so that the time of a step is the time of its kernels. What
`prepare` takes is kept in `host_seconds`.
"""

import time

from backends import splitmix
from layout import Layout, Owed, Stages

NAMES = (
    "bird-cells",
    "bird-batches",
    "nanbu",
    "nanbu-16",
    "nanbu-160",
    "hdsmc-2",
    "hdsmc-3",
    "hdsmc-4",
    "hdsmc-5",
    "stages-2",
    "stages-3",
)

# The ways of making Bird's batches, as (sift, blind, gather); see `Gpu`.
WAYS_OF_THE_BATCHES = (
    (True, 0, True),
    (True, 0, False),
    (False, 0, False),
    (True, 4, False),
    (True, 8, False),
    (False, 8, False),
)


class Bird:
    """Bird's scheme: the pairs of a cell are drawn one after another, each
    from all the pairs of the cell, and a pair finds its particles as the
    pairs before it left them.

    `batches` is how the pairs are made. Without it, one thread makes the
    pairs of one cell in turn, and the cells are made at once. With it, the
    pairs of all the cells are made in batches of pairs that hold no
    particle in common. The two leave the same gas, to the last bit.
    """

    def __init__(self, backend, cells, per_cell, zeta, cost, seed, batches=None):
        self.backend = backend
        self.cells = cells
        self.per_cell = per_cell
        self.cost = cost
        self.batches = batches
        self.pairs = Owed(0.5 * zeta * per_cell, seed)
        self.plan = []
        self.host_seconds = 0.0
        self.last_batches = []

    def prepare(self, steps):
        began = time.perf_counter()
        while len(self.plan) < steps:
            self.plan.append(self.pairs.step())
        self.host_seconds += time.perf_counter() - began

    def step(self, index, clock=None):
        pairs = self.plan[index]
        if self.batches is None:
            self.backend.cells_of_bird(pairs, self.cells, self.per_cell, index, self.cost)
            if clock:
                clock("collide")
        else:
            sift, blind, gather = self.batches
            self.last_batches = self.backend.bird_in_batches(
                pairs, self.cells, self.per_cell, index, self.cost, sift=sift, blind=blind, gather=gather, clock=clock
            )

    def collisions(self, index):
        return self.plan[index] * self.cells


class Rounds:
    """H-DSMC of the order `order`: the rounds of a step one after another,
    the pairs of a round all at once. Order 1 is Nanbu's scheme. With
    `substeps`, a step is that many shorter steps, which is how a scheme of
    the first order is made more accurate. `layout` is how a step is laid
    out: as H-DSMC, or as the stages of Runge and Kutta (layout.py).

    Every cell takes the same layout of a step, each with an order of its
    own of its particles.
    """

    def __init__(self, backend, cells, per_cell, zeta, cost, seed, order, substeps=1, layout=Layout):
        self.backend = backend
        self.cells = cells
        self.per_cell = per_cell
        self.cost = cost
        self.seed = seed
        self.order = order
        self.substeps = substeps
        self.layout = layout(order, zeta / substeps, per_cell, seed)
        self.plan = []
        # What each step leaves of the stress and of the heat flux of a gas
        # of independent particles, by its own layout.
        self.leaves = []
        self.host_seconds = 0.0

    def prepare(self, steps):
        began = time.perf_counter()
        rounds = []
        for _ in range(len(self.plan), steps):
            leaves = [1.0] * len(self.layout.leaves_of_no_step)
            for _ in range(self.substeps):
                rounds.extend(self.layout.step())
                leaves = [a * b for a, b in zip(leaves, self.layout.leaves)]
            self.leaves.append(tuple(leaves))
        tables = self.backend.tables(rounds)
        of_a_part = self.order
        of_a_step = of_a_part * self.substeps
        for begins in range(0, len(tables), of_a_step):
            self.plan.append(
                [tables[begins + part * of_a_part : begins + (part + 1) * of_a_part] for part in range(self.substeps)]
            )
        self.host_seconds += time.perf_counter() - began

    def step(self, index, clock=None):
        for part, rounds in enumerate(self.plan[index]):
            counter = index * self.substeps + part
            key = splitmix(splitmix(self.seed) ^ counter)
            for k, runs in enumerate(rounds, start=1):
                self.backend.round(runs, self.cells, self.per_cell, key, counter, k, self.cost)
                if clock:
                    clock("round %d" % k)

    def collisions(self, index):
        return self.cells * sum(runs[4] for rounds in self.plan[index] for runs in rounds)


def contestant(name, backend, cells, per_cell, zeta, cost, seed, batches=(True, 0, False)):
    if name == "bird-cells":
        return Bird(backend, cells, per_cell, zeta, cost, seed)
    if name == "bird-batches":
        return Bird(backend, cells, per_cell, zeta, cost, seed, batches=batches)
    if name == "nanbu":
        return Rounds(backend, cells, per_cell, zeta, cost, seed, 1)
    if name.startswith("nanbu-"):
        return Rounds(backend, cells, per_cell, zeta, cost, seed, 1, substeps=int(name[6:]))
    if name.startswith("hdsmc-"):
        return Rounds(backend, cells, per_cell, zeta, cost, seed, int(name[6:]))
    if name.startswith("stages-"):
        return Rounds(backend, cells, per_cell, zeta, cost, seed, int(name[7:]), layout=Stages)
    raise ValueError("no contestant is called " + name)
