"""Where a flow runs: a graphics processor, or the processor of a laptop.

Each adds to the backend of the same kind (backends.py) what a flow needs
beside the velocities: the places of the particles across the gap, their
heights where the flow has layers along an axis, their kinds where there
are two, their flight and the walls, the putting of the particles side by
side cell by cell, the collisions of cells that do not hold the same
number of particles, and the sums of what is measured.

The gas is `copies` copies of the flow, each of so many cells
(flow_kernels.h).
"""

import ctypes
import math

from backends import Cpu, Gpu

KEPT = 8
MOMENTS = 11
GAS = 10
EVERY_PAIR = 0xFFFFFFFF
# Where the numbers of a flow lie (flow_kernels.h).
FROM, WIDTH, ACROSS, HEIGHT, ALONG, PER_COPY, TIME_STEP, KINDS = 1, 3, 4, 5, 6, 8, 9, 20
MAXWELL_MOLECULES = [1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]


def shapes_of_the_rings(layers, shells, modes):
    """What the velocity along the radius of each cell is weighed with for
    each ring of vortices: the sine of half a wave across the gap times
    the cosine of so many half waves along the axis."""
    return [
        [
            math.sin(math.pi * (shell + 0.5) / shells) * math.cos(n * math.pi * (layer + 0.5) / layers)
            for layer in range(layers)
            for shell in range(shells)
        ]
        for n in range(1, modes + 1)
    ]


class FlowCpu(Cpu):
    name = "cpu"
    SOURCE = "flow_cpu.c"

    def __init__(self, particles):
        super().__init__(particles)
        self.lib.k_flow_most.restype = ctypes.c_uint32
        self.lib.k_flow_before.restype = ctypes.c_uint64
        self.lib.k_flow_kept.restype = ctypes.c_double
        self.lib.k_flow_plan_of_one.restype = ctypes.c_uint32
        self.lib.k_flow_make.restype = ctypes.c_uint64
        self.lib.k_flow_changed.restype = ctypes.c_uint64
        self.lib.k_flow_folded.restype = ctypes.c_double
        self.x = (ctypes.c_double * particles)()
        self._x = (ctypes.c_double * particles)()
        self._v = (ctypes.c_double * (3 * particles))()
        self.z = self._z = self.kinds = self._kinds = None
        self.set_gas(MAXWELL_MOLECULES)

    def set_gas(self, numbers):
        """The gas, as the kernels are given it (kernels.h)."""
        self.model = list(numbers)
        self._gases = {}

    def _gas(self, cost):
        if cost not in self._gases:
            self._gases[cost] = (ctypes.c_double * GAS)(*([float(cost)] + self.model[1:]))
        return self._gases[cost]

    def set_flow(self, numbers, cells):
        self.flow = (ctypes.c_double * len(numbers))(*numbers)
        self.time_step = numbers[TIME_STEP]
        self.rows = int(numbers[ACROSS]) * int(numbers[ALONG]) * int(numbers[KINDS])
        self.cells = cells
        self.count = (ctypes.c_uint32 * (cells + 1))()
        self.starts = (ctypes.c_uint32 * (cells + 1))()
        self.next = (ctypes.c_uint32 * cells)()
        self.kept = (ctypes.c_double * (KEPT * cells))()
        self.made = (ctypes.c_uint32 * (4 * cells))()
        self.before = (ctypes.c_uint32 * (cells + 1))()
        self.z = self._z = self.kinds = self._kinds = None
        if numbers[ALONG] > 1:
            self.z = (ctypes.c_double * self.particles)()
            self._z = (ctypes.c_double * self.particles)()
        if numbers[KINDS] > 1:
            self.kinds = (ctypes.c_ubyte * self.particles)()
            self._kinds = (ctypes.c_ubyte * self.particles)()
        self.of_the_cells = None

    def start_flow(self, seed, given=None):
        self.k0 = seed & 0xFFFFFFFF
        self.k1 = (seed >> 32) & 0xFFFFFFFF
        table = (ctypes.c_double * len(given))(*given) if given else None
        self.lib.k_flow_start(
            self.x, self.z, self.kinds, self.velocities, self._u64(self.particles), self.flow, table,
            self._u32(self.k0), self._u32(self.k1),
        )
        self.move(0, time_step=0.0)

    def move(self, step, clock=None, time_step=None):
        """Flight for a time step, and the particles side by side cell by
        cell after it."""
        if time_step is None:
            time_step = self.time_step
        ctypes.memset(self.count, 0, 4 * (self.cells + 1))
        self.lib.k_flow_move(
            self.x, self.z, self.kinds, self.velocities, self._u64(self.particles),
            self._u64(self.cells), self.flow, ctypes.c_double(time_step), self._u32(step),
            self._u32(self.k0), self._u32(self.k1), self.count,
        )
        if clock:
            clock("move")
        self.lib.k_flow_starts(self.count, self._u64(self.cells), self.starts)
        ctypes.memmove(self.next, self.starts, 4 * self.cells)
        self.lib.k_flow_scatter(
            self.x, self.z, self.kinds, self.velocities, self._u64(self.particles), self.flow,
            self.next, self._x, self._z, self._kinds, self._v,
        )
        self.x, self._x = self._x, self.x
        self.z, self._z = self._z, self.z
        self.kinds, self._kinds = self._kinds, self.kinds
        self.velocities, self._v = self._v, self.velocities
        if clock:
            clock("sort")

    def sent(self):
        """The particles that a wall sent as a beam in the last flight."""
        return int(self.count[self.cells])

    def set_scheme(self, numbers):
        self.scheme = (ctypes.c_double * len(numbers))(*numbers)
        self.lib.k_flow_owed(
            self.kept, self._u64(self.cells), self.scheme, self._u32(self.k0), self._u32(self.k1)
        )

    def plan(self):
        self.lib.k_flow_plan(self.starts, self.kept, self.made, self._u64(self.cells), self.scheme)

    def most(self, column):
        return int(self.lib.k_flow_most(self.made, self._u64(self.cells), ctypes.c_int(column)))

    def round(self, order, number, slots, key, part, step, cost):
        self.lib.k_flow_round(
            self.velocities, self.kinds, self.starts, self.made, self._u64(self.cells * slots),
            self._u64(slots), ctypes.c_int(order), ctypes.c_int(number), self._u64(key),
            self._u32(part), self._u32(step), self._u32(self.k0), self._u32(self.k1),
            self._gas(cost),
        )

    def rounds_by_cell(self, key, step, cost):
        self.lib.k_flow_cells(
            self.velocities, self.kinds, self.starts, self.kept, self._u64(self.cells), self.scheme,
            self._u64(key), self._u32(step), self._u32(self.k0), self._u32(self.k1),
            self._gas(cost),
        )

    def pairs_before(self, column):
        """Numbers the pairs that the plan gave the cells, those of Bird's
        scheme or of a round by the column of the plan; gives how many."""
        return int(self.lib.k_flow_before(self.made, self._u64(self.cells), ctypes.c_int(column), self.before))

    def pairs_of_bird(self):
        return self.pairs_before(0)

    def round_packed(self, order, number, total, key, part, step, cost):
        self.lib.k_flow_round_packed(
            self.velocities, self.kinds, self.starts, self.made, self.before, self._u64(total),
            self._u64(self.cells), ctypes.c_int(order), ctypes.c_int(number), self._u64(key),
            self._u32(part), self._u32(step), self._u32(self.k0), self._u32(self.k1),
            self._gas(cost),
        )

    def bird_by_cell(self, step, cost, most=EVERY_PAIR):
        self.lib.k_flow_cells_of_bird(
            self.velocities, self.kinds, self.starts, self.made, self.before, self._u64(self.cells),
            self._u32(most), self._u32(self.k0), self._u32(self.k1), self._u32(step),
            self._gas(cost),
        )

    def bird_in_batches_of_a_flow(self, total, step, cost, sift=True, blind=0, gather=False, clock=None):
        if total == 0:
            return []
        first, second, made, held_by = self._tables_of_bird(total)
        slots = self.most(0)
        self.lib.k_flow_pairs_of_bird(
            self.starts, self.made, self.before, self._u64(self.cells * slots), self._u64(slots),
            self._u32(self.k0), self._u32(self.k1), self._u32(step), first, second,
        )
        return self._batches(total, step, cost, sift, blind, gather)

    def _make_the_held(self, threads, some, pointer, step, cost):
        first, second, made, held_by = self._bird
        return self.lib.k_flow_make(
            self.velocities, self.kinds, self._u64(threads), ctypes.c_int(some), pointer, made,
            first, second, held_by, self._u32(self.k0), self._u32(self.k1), self._u32(step),
            self._gas(cost),
        )

    def _make_the_marked(self, marked, step, cost):
        first, second, made, held_by = self._bird
        self.lib.k_flow_marked(
            self.velocities, self.kinds, self._u64(len(marked)),
            (ctypes.c_longlong * len(marked))(*marked), made, first, second, self._u32(self.k0),
            self._u32(self.k1), self._u32(step), self._gas(cost),
        )

    def sums(self):
        """The sums of each row of what is measured, over all the copies."""
        table = (ctypes.c_double * (MOMENTS * self.rows))()
        stretches = max(1, self.particles // 4096)
        self.lib.k_flow_sums(
            self.x, self.z, self.kinds, self.velocities, self.starts, self._u64(self.particles),
            self._u64(stretches), self.flow, table,
        )
        return [list(table[MOMENTS * l : MOMENTS * (l + 1)]) for l in range(self.rows)]

    def sums_of_one(self, moment):
        """One of the sums of each row: for a flow of many rows that is
        looked at often."""
        return [row[moment] for row in self.sums()]

    def look_at_the_cells(self):
        """Adds the velocity along the radius and the particles of every
        cell to what has been added since `forget_the_cells`."""
        if self.of_the_cells is None:
            self.forget_the_cells()
        stretches = max(1, self.particles // 4096)
        self.lib.k_flow_in_the_cells(
            self.x, self.z, self.velocities, self._u64(self.particles), self._u64(stretches),
            self.flow, self.of_the_cells,
        )
        for cell in range(self.cells):
            self.held[cell] += self.count[cell]

    def forget_the_cells(self):
        self.of_the_cells = (ctypes.c_double * self.cells)()
        self.held = [0] * self.cells

    def rings(self, layers, shells, modes=4):
        """For each copy, the strength of each ring of vortices: twice the
        mean over the cells of the mean velocity along the radius times
        the shape of the ring."""
        shapes = shapes_of_the_rings(layers, shells, modes)
        of_a_copy = layers * shells
        out = []
        for copy in range(self.cells // of_a_copy):
            mean = [
                self.of_the_cells[c] / self.held[c] if self.held[c] else 0.0
                for c in range(copy * of_a_copy, (copy + 1) * of_a_copy)
            ]
            out.append([2.0 / of_a_copy * sum(m * s for m, s in zip(mean, shape)) for shape in shapes])
        return out

    def cells_looked_at(self):
        return list(self.of_the_cells), list(self.held)

    def kept_in_all(self, column):
        return float(self.lib.k_flow_kept(self.kept, self._u64(self.cells), ctypes.c_int(column)))

    def counts(self):
        return list(self.count)[: self.cells]

    def copy(self):
        return bytes(self.velocities), bytes(self.x), bytes(self.kept)

    def same_as(self, copy):
        return bytes(self.velocities) == copy[0] and bytes(self.x) == copy[1]

    def changed_since(self, copy):
        """The particles whose velocity is not what it was."""
        before = (ctypes.c_double * (3 * self.particles)).from_buffer_copy(copy[0])
        return int(self.lib.k_flow_changed(self.velocities, before, self._u64(self.particles)))

    def put_back(self, copy):
        ctypes.memmove(self.velocities, copy[0], len(copy[0]))
        ctypes.memmove(self.x, copy[1], len(copy[1]))
        ctypes.memmove(self.kept, copy[2], len(copy[2]))

    def in_their_cells(self):
        """Whether every particle lies in the stretch of its cell."""
        flow = self.flow
        across, along, per_copy = int(flow[ACROSS]), int(flow[ALONG]), int(flow[PER_COPY])
        for cell in range(self.cells):
            for i in range(self.starts[cell], self.starts[cell + 1]):
                place = min(across - 1, max(0, int((self.x[i] - flow[FROM]) / flow[WIDTH])))
                if along > 1:
                    place += across * min(along - 1, max(0, int(self.z[i] / flow[HEIGHT] * along)))
                if (i // per_copy) * across * along + place != cell:
                    return False
        return self.starts[self.cells] == self.particles

    def of_the_kinds(self):
        """How many particles there are of each of two kinds."""
        second = sum(self.kinds) if self.kinds is not None else 0
        return self.particles - second, second

    def one_particle(self, i):
        """Where the particle is and how it moves, for the checks."""
        return (
            self.x[i], self.z[i] if self.z is not None else 0.0,
            [self.velocities[3 * i + a] for a in range(3)],
        )

    def put_one_particle(self, i, x, z, velocity):
        self.x[i] = x
        if self.z is not None:
            self.z[i] = z
        for a in range(3):
            self.velocities[3 * i + a] = velocity[a]

    # For the checks: one cell on its own.
    def plan_of_one(self, n, scheme, kept):
        made = (ctypes.c_uint32 * 4)()
        numbers = (ctypes.c_double * len(scheme))(*scheme)
        held = (ctypes.c_double * KEPT)(*kept)
        self.lib.k_flow_plan_of_one(self._u64(n), numbers, held, made)
        return list(made), list(held)

    def wanted(self, n, scheme):
        out = (ctypes.c_double * 4)()
        kept = (ctypes.c_double * KEPT)()
        self.lib.k_flow_wanted(self._u64(n), (ctypes.c_double * len(scheme))(*scheme), kept, out)
        return list(out)

    def places(self, order, number, s, made):
        out = (ctypes.c_uint64 * 2)()
        self.lib.k_flow_places(
            ctypes.c_int(order), ctypes.c_int(number), self._u64(s), (ctypes.c_uint32 * 4)(*made), out
        )
        return out[0], out[1]

    def folded(self, z, height, ends, along):
        speed = ctypes.c_double(along)
        at = self.lib.k_flow_folded(
            ctypes.c_double(z), ctypes.c_double(height), ctypes.c_int(ends), ctypes.byref(speed)
        )
        return at, speed.value


class FlowGpu(Gpu):
    name = "gpu"
    SOURCES = Gpu.SOURCES + ("flow_kernels.h", "flow_cuda.cu")
    KERNELS = Gpu.KERNELS + (
        "flow_start", "flow_move", "flow_scatter", "flow_sums", "flow_in_the_cells", "flow_owed",
        "flow_plan", "flow_round", "flow_round_packed", "flow_cells", "flow_pairs_of_bird",
        "flow_cells_of_bird", "flow_make", "flow_marked",
    )

    def __init__(self, particles):
        super().__init__(particles)
        cp = self.cp
        self.x = cp.empty(particles, dtype=cp.float64)
        self._x = cp.empty(particles, dtype=cp.float64)
        self._v = cp.empty(3 * particles, dtype=cp.float64)
        self._no_heights = cp.zeros(1, dtype=cp.float64)
        self._no_kinds = cp.zeros(1, dtype=cp.uint8)
        self.z = self._z = self._no_heights
        self.kinds = self._kinds = self._no_kinds
        self.set_gas(MAXWELL_MOLECULES)

    def set_gas(self, numbers):
        """The gas, as the kernels are given it (kernels.h)."""
        self.model = list(numbers)
        self._gases = {}

    def _gas(self, cost):
        if cost not in self._gases:
            numbers = [float(cost)] + self.model[1:]
            self._gases[cost] = self.cp.asarray(self.np.array(numbers, dtype=self.np.float64))
        return self._gases[cost]

    def set_flow(self, numbers, cells):
        cp = self.cp
        # The tables of the flow before this one go back to the card first:
        # a gas of a billion particles leaves little room beside it.
        self.count = self.starts = self.next = self.kept = self.made = self.before = None
        self.of_the_cells = self.held = None
        self.z = self._z = self._no_heights
        self.kinds = self._kinds = self._no_kinds
        cp.get_default_memory_pool().free_all_blocks()
        self.flow = cp.asarray(self.np.array(numbers, dtype=self.np.float64))
        self.time_step = numbers[TIME_STEP]
        self.rows = int(numbers[ACROSS]) * int(numbers[ALONG]) * int(numbers[KINDS])
        self.cells = cells
        self.count = cp.zeros(cells + 1, dtype=cp.uint32)
        self.starts = cp.zeros(cells + 1, dtype=cp.uint32)
        self.next = cp.zeros(cells, dtype=cp.uint32)
        self.kept = cp.zeros(KEPT * cells, dtype=cp.float64)
        self.made = cp.zeros(4 * cells, dtype=cp.uint32)
        self.before = cp.zeros(cells + 1, dtype=cp.uint32)
        if numbers[ALONG] > 1:
            self.z = cp.empty(self.particles, dtype=cp.float64)
            self._z = cp.empty(self.particles, dtype=cp.float64)
        if numbers[KINDS] > 1:
            self.kinds = cp.empty(self.particles, dtype=cp.uint8)
            self._kinds = cp.empty(self.particles, dtype=cp.uint8)

    def start_flow(self, seed, given=None):
        self.k0 = seed & 0xFFFFFFFF
        self.k1 = (seed >> 32) & 0xFFFFFFFF
        u32, u64 = self.np.uint32, self.np.uint64
        table = self.cp.asarray(self.np.array(given or [0.0], dtype=self.np.float64))
        self._launch(
            "flow_start", self.particles, self.x, self.z, self.kinds, self.velocities,
            u64(self.particles), self.flow, table, u32(self.k0), u32(self.k1),
        )
        self.move(0, time_step=0.0)

    def move(self, step, clock=None, time_step=None):
        """Flight for a time step, and the particles side by side cell by
        cell after it."""
        cp = self.cp
        u32, u64, f64 = self.np.uint32, self.np.uint64, self.np.float64
        if time_step is None:
            time_step = self.time_step
        self.count[...] = 0
        self._launch(
            "flow_move", self.particles, self.x, self.z, self.kinds, self.velocities,
            u64(self.particles), u64(self.cells), self.flow, f64(time_step), u32(step),
            u32(self.k0), u32(self.k1), self.count,
        )
        if clock:
            clock("move")
        cp.cumsum(self.count[:-1], dtype=cp.uint32, out=self.starts[1:])
        self.next[...] = self.starts[:-1]
        self._launch(
            "flow_scatter", self.particles, self.x, self.z, self.kinds, self.velocities,
            u64(self.particles), self.flow, self.next, self._x, self._z, self._kinds, self._v,
        )
        self.x, self._x = self._x, self.x
        self.z, self._z = self._z, self.z
        self.kinds, self._kinds = self._kinds, self.kinds
        self.velocities, self._v = self._v, self.velocities
        if clock:
            clock("sort")

    def sent(self):
        """The particles that a wall sent as a beam in the last flight."""
        return int(self.count[self.cells])

    def set_scheme(self, numbers):
        self.scheme = self.cp.asarray(self.np.array(numbers, dtype=self.np.float64))
        self._launch(
            "flow_owed", self.cells, self.kept, self.np.uint64(self.cells), self.scheme,
            self.np.uint32(self.k0), self.np.uint32(self.k1),
        )

    def plan(self):
        self._launch(
            "flow_plan", self.cells, self.starts, self.kept, self.made, self.np.uint64(self.cells),
            self.scheme,
        )

    def most(self, column):
        return int(self.made[column::4].max())

    def round(self, order, number, slots, key, part, step, cost):
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        threads = self.cells * slots
        self._launch(
            "flow_round", threads, self.velocities, self.kinds, self.starts, self.made, u64(threads),
            u64(slots), i32(order), i32(number), u64(key), u32(part), u32(step), u32(self.k0),
            u32(self.k1), self._gas(cost),
        )

    def rounds_by_cell(self, key, step, cost):
        u32, u64 = self.np.uint32, self.np.uint64
        self._launch(
            "flow_cells", self.cells, self.velocities, self.kinds, self.starts, self.kept,
            u64(self.cells), self.scheme, u64(key), u32(step), u32(self.k0), u32(self.k1),
            self._gas(cost),
        )

    def pairs_before(self, column):
        """Numbers the pairs that the plan gave the cells, those of Bird's
        scheme or of a round by the column of the plan; gives how many."""
        cp = self.cp
        cp.cumsum(self.made[column::4], dtype=cp.uint32, out=self.before[1:])
        return int(self.before[-1])

    def pairs_of_bird(self):
        return self.pairs_before(0)

    def round_packed(self, order, number, total, key, part, step, cost):
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        self._launch(
            "flow_round_packed", total, self.velocities, self.kinds, self.starts, self.made,
            self.before, u64(total), u64(self.cells), i32(order), i32(number), u64(key), u32(part),
            u32(step), u32(self.k0), u32(self.k1), self._gas(cost),
        )

    def bird_by_cell(self, step, cost, most=EVERY_PAIR):
        u32, u64 = self.np.uint32, self.np.uint64
        self._launch(
            "flow_cells_of_bird", self.cells, self.velocities, self.kinds, self.starts, self.made,
            self.before, u64(self.cells), u32(most), u32(self.k0), u32(self.k1), u32(step),
            self._gas(cost),
        )

    def bird_in_batches_of_a_flow(self, total, step, cost, sift=True, blind=0, gather=False, clock=None):
        if total == 0:
            return []
        u32, u64 = self.np.uint32, self.np.uint64
        first, second, made, held_by = self._tables_of_bird(total)
        slots = self.most(0)
        threads = self.cells * slots
        self._launch(
            "flow_pairs_of_bird", threads, self.starts, self.made, self.before, u64(threads),
            u64(slots), u32(self.k0), u32(self.k1), u32(step), first, second,
        )
        if clock:
            clock("draw")
        return self._batches(total, step, cost, sift, blind, gather, clock)

    def _make_the_held(self, threads, some, pointer, step, cost):
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        first, second, made, held_by = self._bird
        self._launch(
            "flow_make", threads, self.velocities, self.kinds, u64(threads), i32(some), pointer,
            made, first, second, held_by, u32(self.k0), u32(self.k1), u32(step), self._gas(cost),
        )

    def _make_the_marked(self, marked, step, cost):
        u32, u64 = self.np.uint32, self.np.uint64
        first, second, made, held_by = self._bird
        self._launch(
            "flow_marked", int(marked.size), self.velocities, self.kinds, u64(int(marked.size)),
            marked, made, first, second, u32(self.k0), u32(self.k1), u32(step), self._gas(cost),
        )

    def sums(self):
        """The sums of each row of what is measured, over all the copies."""
        table = self.cp.zeros(MOMENTS * self.rows, dtype=self.cp.float64)
        stretches = max(1, self.particles // 4096)
        u64 = self.np.uint64
        self._launch(
            "flow_sums", stretches, self.x, self.z, self.kinds, self.velocities, self.starts,
            u64(self.particles), u64(stretches), self.flow, table,
        )
        return self.cp.asnumpy(table).reshape(self.rows, MOMENTS).tolist()

    def sums_of_one(self, moment):
        """One of the sums of each row: for a flow of many rows that is
        looked at often."""
        table = self.cp.zeros(MOMENTS * self.rows, dtype=self.cp.float64)
        stretches = max(1, self.particles // 4096)
        u64 = self.np.uint64
        self._launch(
            "flow_sums", stretches, self.x, self.z, self.kinds, self.velocities, self.starts,
            u64(self.particles), u64(stretches), self.flow, table,
        )
        return self.cp.asnumpy(table[moment::MOMENTS]).tolist()

    def look_at_the_cells(self):
        """Adds the velocity along the radius and the particles of every
        cell to what has been added since `forget_the_cells`."""
        if self.of_the_cells is None:
            self.forget_the_cells()
        stretches = max(1, self.particles // 4096)
        u64 = self.np.uint64
        self._launch(
            "flow_in_the_cells", stretches, self.x, self.z, self.velocities, u64(self.particles),
            u64(stretches), self.flow, self.of_the_cells,
        )
        self.held += self.count[:-1]

    def forget_the_cells(self):
        cp = self.cp
        self.of_the_cells = cp.zeros(self.cells, dtype=cp.float64)
        self.held = cp.zeros(self.cells, dtype=cp.float64)

    def rings(self, layers, shells, modes=4):
        """For each copy, the strength of each ring of vortices: twice the
        mean over the cells of the mean velocity along the radius times
        the shape of the ring."""
        cp = self.cp
        of_a_copy = layers * shells
        shapes = cp.asarray(self.np.array(shapes_of_the_rings(layers, shells, modes)))
        mean = cp.where(self.held > 0, self.of_the_cells / cp.maximum(self.held, 1.0), 0.0)
        strengths = 2.0 / of_a_copy * (mean.reshape(-1, of_a_copy) @ shapes.T)
        return cp.asnumpy(strengths).tolist()

    def kept_in_all(self, column):
        return float(self.kept[column::KEPT].sum())

    def counts(self):
        return self.cp.asnumpy(self.count[:-1]).tolist()

    def copy(self):
        return self.velocities.copy(), self.x.copy(), self.kept.copy()

    def same_as(self, copy):
        return bool(self.cp.array_equal(self.velocities, copy[0])) and bool(
            self.cp.array_equal(self.x, copy[1])
        )

    def changed_since(self, copy):
        """The particles whose velocity is not what it was."""
        differ = (self.velocities != copy[0]).reshape(-1, 3).any(axis=1)
        return int(differ.sum())

    def put_back(self, copy):
        self.velocities[...] = copy[0]
        self.x[...] = copy[1]
        self.kept[...] = copy[2]

    def in_their_cells(self):
        """Whether every particle lies in the stretch of its cell."""
        cp = self.cp
        flow = self.cp.asnumpy(self.flow)
        across, along, per_copy = int(flow[ACROSS]), int(flow[ALONG]), int(flow[PER_COPY])
        place = cp.clip(((self.x - flow[FROM]) / flow[WIDTH]).astype(cp.int64), 0, across - 1)
        if along > 1:
            place += across * cp.clip((self.z / flow[HEIGHT] * along).astype(cp.int64), 0, along - 1)
        at = cp.arange(self.particles, dtype=cp.int64)
        cell = at // per_copy * (across * along) + place
        starts = self.starts.astype(cp.int64)
        inside = (at >= starts[cell]) & (at < starts[cell + 1])
        return bool(inside.all()) and int(self.starts[-1]) == self.particles

    def of_the_kinds(self):
        """How many particles there are of each of two kinds."""
        second = int(self.kinds.sum()) if self.kinds.size > 1 else 0
        return self.particles - second, second

    def one_particle(self, i):
        """Where the particle is and how it moves, for the checks."""
        return (
            float(self.x[i]), float(self.z[i]) if self.z.size > 1 else 0.0,
            [float(self.velocities[3 * i + a]) for a in range(3)],
        )

    def put_one_particle(self, i, x, z, velocity):
        self.x[i] = x
        if self.z.size > 1:
            self.z[i] = z
        for a in range(3):
            self.velocities[3 * i + a] = velocity[a]

    def cells_looked_at(self):
        return self.cp.asnumpy(self.of_the_cells).tolist(), self.cp.asnumpy(self.held).tolist()
