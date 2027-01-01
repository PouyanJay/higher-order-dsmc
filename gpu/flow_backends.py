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

from backends import Cpu, Gpu, _library

KEPT = 8
MOMENTS = 11
GAS = 15
# Where the table of a force begins, if a gas has one.
FORCE = 14
EVERY_PAIR = 0xFFFFFFFF
# A carried pair as the kernels write it down (flow_kernels.h), in words
# of eight bytes.
WORDS_OF_A_CARRIED = 11
# The same for two molecules that turn, whose path has more to it, and the
# numbers of one of their particles: its velocity and its turning.
WORDS_OF_TWO_MOLECULES_CARRIED = 23
MOLECULES = "HDSMC_MOLECULES"
CHECKS_OF_MOLECULES = ("flow_pull_of_molecules", "flow_paths_of_molecules", "flow_pairs_of_molecules")
# Where the numbers of a flow lie (flow_kernels.h).
SHAPE, FROM, WIDTH, ACROSS, HEIGHT, ALONG, PER_COPY, TIME_STEP, KINDS = 0, 1, 3, 4, 5, 6, 8, 9, 20
# The shape that is a stream past a cylinder, the sums of a cell that is
# looked into and those of a column of its wall.
PAST_A_CYLINDER, LOOKED, SURFACE = 2, 8, 5
MAXWELL_MOLECULES = [1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]


def as_the_kernels_take_it(numbers):
    """The numbers of a gas, with nothing for those it does not give: a
    gas whose collisions are not followed along their path has no well."""
    return list(numbers) + [0.0] * (GAS - len(numbers))


def of_molecules(model):
    """Whether the gas is of molecules that turn: its force is then given
    as the sites of a molecule, their number under nothing (kernels.h)."""
    return model[FORCE] < 0.0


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
        self._defined = ()
        self.words_of_a_carried = WORDS_OF_A_CARRIED
        self._results()
        self.x = (ctypes.c_double * particles)()
        self._x = (ctypes.c_double * particles)()
        self._v = (ctypes.c_double * (self.width * particles))()
        self.z = self._z = self.kinds = self._kinds = None
        self._carried = self._turns = None
        self._left = 0
        self.carried_at_the_most = self.carried_in_all = 0
        self._forces = {}
        self.set_gas(MAXWELL_MOLECULES)

    def _results(self):
        """What the functions of the library give back."""
        self.lib.k_make.restype = ctypes.c_uint64
        self.lib.k_flow_most.restype = ctypes.c_uint32
        self.lib.k_flow_parts.restype = ctypes.c_uint32
        self.lib.k_flow_before.restype = ctypes.c_uint64
        self.lib.k_flow_kept.restype = ctypes.c_double
        self.lib.k_flow_plan_of_one.restype = ctypes.c_uint32
        self.lib.k_flow_make.restype = ctypes.c_uint64
        self.lib.k_flow_changed.restype = ctypes.c_uint64
        self.lib.k_flow_folded.restype = ctypes.c_double

    def set_gas(self, numbers):
        """The gas, as the kernels are given it (kernels.h). For molecules
        that turn the kernels are compiled another way: a particle then
        has six numbers, and the gas that was there is gone."""
        self.model = as_the_kernels_take_it(numbers)
        self._gases = {}
        defined = (MOLECULES,) if of_molecules(self.model) else ()
        if defined != self._defined:
            self._defined = defined
            self.lib = ctypes.CDLL(_library(self.SOURCE, defined))
            self._results()
            self.width = 6 if defined else 3
            self.words_of_a_carried = WORDS_OF_TWO_MOLECULES_CARRIED if defined else WORDS_OF_A_CARRIED
            self.velocities = (ctypes.c_double * (self.width * self.particles))()
            self._v = (ctypes.c_double * (self.width * self.particles))()
            self._carried = self._turns = None
            self._left = 0

    def _gas(self, cost):
        if cost not in self._gases:
            self._gases[cost] = (ctypes.c_double * len(self.model))(*([float(cost)] + self.model[1:]))
        return self._gases[cost]

    def set_flow(self, numbers, cells):
        self.flow = (ctypes.c_double * len(numbers))(*numbers)
        self.time_step = numbers[TIME_STEP]
        self.rows = int(numbers[ACROSS]) * int(numbers[ALONG]) * int(numbers[KINDS])
        self.cells = cells
        self.count = (ctypes.c_uint32 * (cells + 1))()
        self.starts = (ctypes.c_uint32 * (cells + 1))()
        # One more for the store of a stream, which lies after the cells.
        self.next = (ctypes.c_uint32 * (cells + 1))()
        self.forget_the_stream()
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
            self._u32(self.k0), self._u32(self.k1), self.count, self.starts, self.of_the_wall,
        )
        if clock:
            clock("move")
        self.lib.k_flow_starts(self.count, self._u64(self.cells), self.starts)
        ctypes.memmove(self.next, self.starts, 4 * (self.cells + 1))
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

    def inside(self):
        """The particles of a stream that are not in its store."""
        return int(self.starts[self.cells])

    def forget_the_stream(self):
        """Begins again to add up what a stream gives the wall of its
        cylinder and what its cells hold."""
        self.of_the_wall = (ctypes.c_double * (SURFACE * int(self.flow[ALONG])))()
        self.looked = (ctypes.c_double * (LOOKED * self.cells))() if self.flow[SHAPE] == PAST_A_CYLINDER else None

    def look_into_the_cells(self):
        self.lib.k_flow_look(self.velocities, self.starts, self._u64(self.cells), self.looked)

    def of_the_stream(self):
        """What has been added up: the rows of the wall, column by column,
        and those of the cells."""
        rows = lambda table, wide: [list(table[i : i + wide]) for i in range(0, len(table), wide)]
        return rows(self.of_the_wall, SURFACE), rows(self.looked, LOOKED)

    def set_scheme(self, numbers):
        self.scheme = (ctypes.c_double * len(numbers))(*numbers)
        self.active_parts = int(numbers[2])
        self.lib.k_flow_owed(
            self.kept, self._u64(self.cells), self.scheme, self._u32(self.k0), self._u32(self.k1)
        )

    def required_parts(self):
        return int(self.lib.k_flow_parts(self.starts, self.kept, self._u64(self.cells), self.scheme))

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

    def round_tested(self, order, number, total, key, part, step, cost):
        """A round in two halves: the pairs are asked whether they pass
        the test, and those that do are made. Gives how many passed."""
        flags = (ctypes.c_ubyte * total)()
        args = (
            self._u64(self.cells), ctypes.c_int(order), ctypes.c_int(number), self._u64(key),
            self._u32(part), self._u32(step), self._u32(self.k0), self._u32(self.k1),
            self._gas(cost),
        )
        self.lib.k_flow_round_tested(
            self.velocities, self.kinds, self.starts, self.made, self.before, self._u64(total),
            *args, flags,
        )
        passed = [t for t in range(total) if flags[t]]
        self.lib.k_flow_round_of_the_passed(
            self.velocities, self.kinds, self.starts, self.made, self.before,
            self._u64(len(passed)), (ctypes.c_longlong * len(passed))(*passed), *args,
        )
        return len(passed)

    def _room_for_the_carried(self, room):
        """Room to write down `room` carried pairs (flow_kernels.h) in the
        list that the next kernels write into."""
        if self._turns is None:
            self._turns = (ctypes.c_uint32 * self.particles)()
            self._served = (ctypes.c_uint32 * self.particles)()
            self._counts = (ctypes.c_uint32 * 3)()
            self._before = [0, 0, 0]
            self._left = 0
            self._carried = (ctypes.c_uint64 * self.words_of_a_carried)()
            self._next = None
            self._room = [1, 0]
        if room > self._room[1]:
            self._room[1] = room + room // 4 + 256
            self._next = (ctypes.c_uint64 * (self.words_of_a_carried * self._room[1]))()

    def round_unwaited(self, order, number, total, key, part, step, cost, budget):
        """A round whose pairs are given `budget` steps for their paths:
        those not at their end are carried, and gone on with beside the
        rounds that follow. Gives how many pairs are carried still."""
        self._room_for_the_carried((self._left if self._turns is not None else 0) + total)
        left = self._left
        passed = (ctypes.c_uint32 * max(total, 1))()
        args = (
            self._u64(self.cells), ctypes.c_int(order), ctypes.c_int(number), self._u64(key),
            self._u32(part),
        )
        more = (self._u32(step), self._u32(self.k0), self._u32(self.k1), self._gas(cost))
        before = (self._u32(self._before[0]), self._u32(self._before[1]))
        self.lib.k_flow_round_asked(
            self.velocities, self.kinds, self.starts, self.made, self.before, self._u64(total),
            *args, *more, ctypes.c_int(left > 0), self._turns, self._served, passed, self._next,
            self._counts, *before,
        )
        self.lib.k_flow_round_unwaited(
            self.velocities, self.kinds, self.starts, self.made, self.before,
            self._u64(left + total), self._u64(left), passed, *args, *more, ctypes.c_int(budget),
            self._turns, self._served, self._carried, self._next, self._counts, *before,
        )
        return self._let_go()

    def _let_go(self):
        """Lets the particles of the carried pairs that are made go, and
        writes the others into the other list, which is then the list of
        the carried. Gives how many pairs are carried still."""
        if self._left:
            self.lib.k_flow_let_go(
                self._u64(self._left), self._carried, self._served, self._next, self._counts,
                self._u32(self._before[1]),
            )
        now = list(self._counts)
        self._left = (now[1] - self._before[1]) & 0xFFFFFFFF
        self.carried_in_all += (now[2] - self._before[2]) & 0xFFFFFFFF
        self._before = now
        self._carried, self._next = self._next, self._carried
        self._room.reverse()
        self.carried_at_the_most = max(self.carried_at_the_most, self._left)
        return self._left

    def make_the_carried(self, step, cost):
        """Every pair that is carried still is made, before the particles
        fly. Gives how many turns it took."""
        if self._turns is None:
            return 0
        turns = 0
        while self._left:
            self._room_for_the_carried(self._left)
            self.lib.k_flow_carried(
                self.velocities, self.kinds, self._u64(self._left), self._u32(step),
                self._u32(self.k0), self._u32(self.k1), self._gas(cost), ctypes.c_int(-1),
                self._served, self._carried,
            )
            self._let_go()
            turns += 1
        return turns

    def every_particle_is_free(self):
        """Whether no particle is held by a carried pair."""
        if self._turns is None:
            return True
        return all(self._turns[i] == self._served[i] for i in range(self.particles))

    def _turn_down(self, threads, some, pointer, step, cost):
        first, second, made, held_by = self._bird
        self.lib.k_flow_turned_down(
            self.velocities, self.kinds, self._u64(threads), ctypes.c_int(some), pointer, made,
            first, second, self._u32(self.k0), self._u32(self.k1), self._u32(step),
            self._gas(cost),
        )

    def collide_pairs(self, pairs):
        """For the checks: the particles 2p and 2p + 1 as the pair p, each
        put to the test of the gas and made if it passes."""
        self.lib.k_flow_collide(
            self.velocities, self.kinds, self._u64(pairs), self._u32(self.k0), self._u32(self.k1),
            self._gas(1),
        )

    def path(self, impact, energy, reach, stride, by_way=False, force=None):
        """One collision followed along its path: the cosine and the sine
        of the angle it turns by, and its steps."""
        out = (ctypes.c_double * 3)()
        if force not in self._forces:
            numbers = force.numbers() if force else [0.0]
            self._forces[force] = (ctypes.c_double * len(numbers))(*numbers)
        self.lib.k_flow_path(
            ctypes.c_double(impact), ctypes.c_double(energy), ctypes.c_double(reach),
            ctypes.c_double(stride), ctypes.c_int(1 if by_way else 0), self._forces[force], out,
        )
        return out[0], out[1], int(out[2])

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

    def velocities_by_place(self, start, width, across, lowest, step, bins, component=0):
        """How many particles there are, over all the copies, by their
        place in `across` columns and by a component of their velocity in
        `bins` bins (flow_kernels.h), column by column."""
        table = (ctypes.c_uint32 * (across * bins))()
        how = (ctypes.c_double * 5)(start, width, lowest, step, float(component))
        self.lib.k_flow_velocities(
            self.x, self.velocities, self._u64(self.particles), how, self._u32(across), self._u32(bins), table
        )
        return [list(table[c * bins : (c + 1) * bins]) for c in range(across)]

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
        before = (ctypes.c_double * (self.width * self.particles)).from_buffer_copy(copy[0])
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
            [self.velocities[self.width * i + a] for a in range(3)],
        )

    def put_one_particle(self, i, x, z, velocity):
        """`velocity` may have the turning of a molecule after it."""
        self.x[i] = x
        if self.z is not None:
            self.z[i] = z
        for a in range(len(velocity)):
            self.velocities[self.width * i + a] = velocity[a]

    # For molecules that turn (kernels.h), and the checks of them.
    def numbers_of_the_particles(self):
        """The six numbers of every particle, as rows."""
        w = self.width
        return [list(self.velocities[w * i : w * i + w]) for i in range(self.particles)]

    def put_the_particles(self, rows):
        flat = [x for row in rows for x in row]
        ctypes.memmove(self.velocities, (ctypes.c_double * len(flat))(*flat), 8 * len(flat))

    def warm_the_turning(self, factor):
        """Every turning made longer by a factor: its temperature goes as
        the square of it."""
        for i in range(self.particles):
            for a in (3, 4, 5):
                self.velocities[6 * i + a] *= factor

    def pull_of_molecules(self, places):
        """For each (centre of the first as the second sees it, axis, axis):
        the energy, the push on the first, and the two sums that the twists
        are made of."""
        flat = [x for row in places for x in row]
        out = (ctypes.c_double * (10 * len(places)))()
        self.lib.k_flow_pull_of_molecules(
            (ctypes.c_double * len(flat))(*flat), self._u64(len(places)), self._gas(1), out
        )
        return [list(out[10 * i : 10 * i + 10]) for i in range(len(places))]

    def paths_of_molecules(self, states, energies, budget=-1):
        """Paths from where they are given, each with the energy that its
        steps are taken from: where they end, and their steps (under
        nothing for one that is not at its end)."""
        flat = (ctypes.c_double * (18 * len(states)))(*[x for row in states for x in row])
        steps = (ctypes.c_int * len(states))()
        self.lib.k_flow_paths_of_molecules(
            flat, (ctypes.c_double * len(energies))(*energies), self._u64(len(states)), self._gas(1),
            ctypes.c_int(budget), steps,
        )
        return [list(flat[18 * i : 18 * i + 18]) for i in range(len(states))], list(steps)

    def pairs_of_molecules(self, pairs):
        """The particles 2p and 2p + 1 as the pair p, each put to the test
        and made if it passes: the steps of each path, nothing for a pair
        that was turned down."""
        steps = (ctypes.c_int * pairs)()
        self.lib.k_flow_pairs_of_molecules(
            self.velocities, self.kinds, self._u64(pairs), self._u32(self.k0), self._u32(self.k1),
            self._gas(1), steps,
        )
        return list(steps)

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

    def members(self, order, number, s, made, n, keys):
        """The two particles of a pair, and not their places only."""
        out = (ctypes.c_uint64 * 2)()
        self.lib.k_flow_members(
            ctypes.c_int(order), ctypes.c_int(number), self._u64(s), (ctypes.c_uint32 * 4)(*made),
            self._u64(n), (ctypes.c_uint32 * len(keys))(*keys), out,
        )
        return out[0], out[1]

    def place_in_the_order(self, place, n, keys):
        self.lib.k_flow_order.restype = ctypes.c_uint64
        return self.lib.k_flow_order(self._u64(place), self._u64(n), (ctypes.c_uint32 * len(keys))(*keys))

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
        "flow_parts", "flow_plan", "flow_round", "flow_round_packed", "flow_cells", "flow_pairs_of_bird",
        "flow_cells_of_bird", "flow_make", "flow_marked", "flow_turned_down", "flow_round_tested",
        "flow_round_of_the_passed", "flow_round_asked", "flow_round_unwaited",
        "flow_carried", "flow_let_go", "flow_velocities", "flow_look",
    )
    MORE_KERNELS = {MOLECULES: CHECKS_OF_MOLECULES}

    def __init__(self, particles):
        super().__init__(particles)
        cp = self.cp
        self.words_of_a_carried = WORDS_OF_A_CARRIED
        self.x = cp.empty(particles, dtype=cp.float64)
        self._x = cp.empty(particles, dtype=cp.float64)
        self._v = cp.empty(self.width * particles, dtype=cp.float64)
        self._no_heights = cp.zeros(1, dtype=cp.float64)
        self._no_kinds = cp.zeros(1, dtype=cp.uint8)
        self.z = self._z = self._no_heights
        self.kinds = self._kinds = self._no_kinds
        self._flags = self._passed = None
        self._carried = self._turns = None
        self._left = 0
        self.carried_at_the_most = self.carried_in_all = 0
        self._stream = False
        self.set_gas(MAXWELL_MOLECULES)

    def _build(self):
        """The force of a table, molecules that turn and the stream past a
        cylinder have kernels of their own (kernels.h, flow_kernels.h).
        A particle of molecules that turn has six numbers and not three:
        where the gas changes from the one to the other, the gas that was
        there is gone."""
        molecules = of_molecules(self.model)
        names = (("HDSMC_TABLE",) if self.model[FORCE] > 0.0 else ()) + ((MOLECULES,) if molecules else ())
        self.build(*(names + (("HDSMC_STREAM",) if self._stream else ())))
        width = 6 if molecules else 3
        if width != self.width:
            cp = self.cp
            self.width = width
            self.words_of_a_carried = WORDS_OF_TWO_MOLECULES_CARRIED if molecules else WORDS_OF_A_CARRIED
            self.velocities = self._v = None
            self._carried = self._next = self._turns = None
            self._left = 0
            cp.get_default_memory_pool().free_all_blocks()
            self.velocities = cp.empty(width * self.particles, dtype=cp.float64)
            self._v = cp.empty(width * self.particles, dtype=cp.float64)

    def set_gas(self, numbers):
        """The gas, as the kernels are given it (kernels.h)."""
        self.model = as_the_kernels_take_it(numbers)
        self._build()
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
        self._stream = numbers[SHAPE] == PAST_A_CYLINDER
        self._build()
        self.time_step = numbers[TIME_STEP]
        self.rows = int(numbers[ACROSS]) * int(numbers[ALONG]) * int(numbers[KINDS])
        self.cells = cells
        self.columns = int(numbers[ALONG])
        self.forget_the_stream()
        self.count = cp.zeros(cells + 1, dtype=cp.uint32)
        self.starts = cp.zeros(cells + 1, dtype=cp.uint32)
        # One more for the store of a stream, which lies after the cells.
        self.next = cp.zeros(cells + 1, dtype=cp.uint32)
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
            u32(self.k0), u32(self.k1), self.count, self.starts, self.of_the_wall,
        )
        if clock:
            clock("move")
        cp.cumsum(self.count[:-1], dtype=cp.uint32, out=self.starts[1:])
        self.next[...] = self.starts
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

    def inside(self):
        """The particles of a stream that are not in its store."""
        return int(self.starts[self.cells])

    def forget_the_stream(self):
        """Begins again to add up what a stream gives the wall of its
        cylinder and what its cells hold."""
        cp = self.cp
        self.of_the_wall = cp.zeros(SURFACE * self.columns, dtype=cp.float64)
        self.looked = cp.zeros(LOOKED * self.cells, dtype=cp.float64) if self._stream else None

    def look_into_the_cells(self):
        self._launch("flow_look", self.cells, self.velocities, self.starts, self.np.uint64(self.cells), self.looked)

    def of_the_stream(self):
        """What has been added up: the rows of the wall, column by column,
        and those of the cells."""
        rows = lambda table, wide: self.cp.asnumpy(table).reshape(-1, wide).tolist()
        return rows(self.of_the_wall, SURFACE), rows(self.looked, LOOKED)

    def set_scheme(self, numbers):
        self.scheme = self.cp.asarray(self.np.array(numbers, dtype=self.np.float64))
        self.active_parts = int(numbers[2])
        self._launch(
            "flow_owed", self.cells, self.kept, self.np.uint64(self.cells), self.scheme,
            self.np.uint32(self.k0), self.np.uint32(self.k1),
        )

    def required_parts(self):
        # Borrow the prefix-sum workspace until the next round. Keep before[0] zero.
        parts = self.before[1:]
        self._launch(
            "flow_parts", self.cells, self.starts, self.kept, self.np.uint64(self.cells),
            self.scheme, parts,
        )
        return int(parts.max())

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

    def round_tested(self, order, number, total, key, part, step, cost):
        """A round in two halves: the pairs are asked whether they pass
        the test, and those that do are made. Gives how many passed."""
        cp = self.cp
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        if self._flags is None or self._flags.size < total:
            self._flags = None
            self._flags = cp.empty(total + total // 8 + 1024, dtype=cp.uint8)
        args = (
            u64(self.cells), i32(order), i32(number), u64(key), u32(part), u32(step),
            u32(self.k0), u32(self.k1), self._gas(cost),
        )
        self._launch(
            "flow_round_tested", total, self.velocities, self.kinds, self.starts, self.made,
            self.before, u64(total), *args, self._flags,
        )
        passed = cp.flatnonzero(self._flags[:total])
        count = int(passed.size)
        if count:
            self._launch(
                "flow_round_of_the_passed", count, self.velocities, self.kinds, self.starts,
                self.made, self.before, u64(count), passed, *args,
            )
        return count

    def _room_for_the_carried(self, room):
        """Room to write down `room` carried pairs (flow_kernels.h) in the
        list that the next kernels write into."""
        cp = self.cp
        if self._turns is None:
            self._turns = cp.zeros(self.particles, dtype=cp.uint32)
            self._served = cp.zeros(self.particles, dtype=cp.uint32)
            self._counts = cp.zeros(3, dtype=cp.uint32)
            self._before = [0, 0, 0]
            self._left = 0
            self._carried = cp.empty(self.words_of_a_carried, dtype=cp.uint64)
            self._next = None
            self._room = [1, 0]
        if room > self._room[1]:
            self._next = None
            self._room[1] = room + room // 4 + 4096
            self._next = cp.empty(self.words_of_a_carried * self._room[1], dtype=cp.uint64)

    def round_unwaited(self, order, number, total, key, part, step, cost, budget):
        """A round whose pairs are given `budget` steps for their paths:
        those not at their end are carried, and gone on with beside the
        rounds that follow. Gives how many pairs are carried still.

        The processor asks the card for nothing but the three numbers of
        `_let_go`, once: the pairs that passed are counted up on the card,
        and the kernel that makes them is launched over as many threads as
        pairs were asked."""
        cp = self.cp
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        self._room_for_the_carried((self._left if self._turns is not None else 0) + total)
        left = self._left
        if self._passed is None or self._passed.size < total:
            self._passed = None
            self._passed = cp.empty(total + total // 8 + 1024, dtype=cp.uint32)
        args = (u64(self.cells), i32(order), i32(number), u64(key), u32(part))
        more = (u32(step), u32(self.k0), u32(self.k1), self._gas(cost))
        before = (u32(self._before[0]), u32(self._before[1]))
        self._launch(
            "flow_round_asked", total, self.velocities, self.kinds, self.starts, self.made,
            self.before, u64(total), *args, *more, i32(left > 0), self._turns, self._served,
            self._passed, self._next, self._counts, *before,
        )
        self._launch(
            "flow_round_unwaited", left + total, self.velocities, self.kinds, self.starts,
            self.made, self.before, u64(left + total), u64(left), self._passed, *args, *more,
            i32(budget), self._turns, self._served, self._carried, self._next, self._counts,
            *before,
        )
        return self._let_go()

    def _let_go(self):
        """Lets the particles of the carried pairs that are made go, and
        writes the others into the other list, which is then the list of
        the carried. Gives how many pairs are carried still."""
        if self._left:
            self._launch(
                "flow_let_go", self._left, self.np.uint64(self._left), self._carried,
                self._served, self._next, self._counts, self.np.uint32(self._before[1]),
            )
        now = [int(n) for n in self._counts.get()]
        self._left = (now[1] - self._before[1]) & 0xFFFFFFFF
        self.carried_in_all += (now[2] - self._before[2]) & 0xFFFFFFFF
        self._before = now
        self._carried, self._next = self._next, self._carried
        self._room.reverse()
        self.carried_at_the_most = max(self.carried_at_the_most, self._left)
        return self._left

    def make_the_carried(self, step, cost):
        """Every pair that is carried still is made, before the particles
        fly. Gives how many turns it took."""
        if self._turns is None:
            return 0
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        turns = 0
        while self._left:
            self._room_for_the_carried(self._left)
            self._launch(
                "flow_carried", self._left, self.velocities, self.kinds, u64(self._left),
                u32(step), u32(self.k0), u32(self.k1), self._gas(cost), i32(-1), self._served,
                self._carried,
            )
            self._let_go()
            turns += 1
        return turns

    def every_particle_is_free(self):
        """Whether no particle is held by a carried pair."""
        if self._turns is None:
            return True
        return bool((self._turns == self._served).all())

    def _turn_down(self, threads, some, pointer, step, cost):
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        first, second, made, held_by = self._bird
        self._launch(
            "flow_turned_down", threads, self.velocities, self.kinds, u64(threads), i32(some),
            pointer, made, first, second, u32(self.k0), u32(self.k1), u32(step), self._gas(cost),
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

    def velocities_by_place(self, start, width, across, lowest, step, bins, component=0):
        """How many particles there are, over all the copies, by their
        place in `across` columns and by a component of their velocity in
        `bins` bins (flow_kernels.h), column by column."""
        u32, u64 = self.np.uint32, self.np.uint64
        table = self.cp.zeros(across * bins, dtype=self.cp.uint32)
        how = self.cp.asarray(self.np.array([start, width, lowest, step, float(component)], dtype=self.np.float64))
        self._launch(
            "flow_velocities", self.particles, self.x, self.velocities, u64(self.particles), how, u32(across),
            u32(bins), table,
        )
        return self.cp.asnumpy(table).reshape(across, bins).tolist()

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
        differ = (self.velocities != copy[0]).reshape(-1, self.width).any(axis=1)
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
            [float(self.velocities[self.width * i + a]) for a in range(3)],
        )

    def put_one_particle(self, i, x, z, velocity):
        """`velocity` may have the turning of a molecule after it."""
        self.x[i] = x
        if self.z.size > 1:
            self.z[i] = z
        for a in range(len(velocity)):
            self.velocities[self.width * i + a] = velocity[a]

    # For molecules that turn (kernels.h), and the checks of them.
    def numbers_of_the_particles(self):
        """The six numbers of every particle, as rows."""
        return self.cp.asnumpy(self.velocities).reshape(-1, self.width)

    def put_the_particles(self, rows):
        flat = self.np.ascontiguousarray(rows, dtype=self.np.float64).reshape(-1)
        self.velocities[: flat.size] = self.cp.asarray(flat)

    def warm_the_turning(self, factor):
        """Every turning made longer by a factor: its temperature goes as
        the square of it."""
        self.velocities.reshape(-1, 6)[:, 3:] *= factor

    def pull_of_molecules(self, places):
        """For each (centre of the first as the second sees it, axis, axis):
        the energy, the push on the first, and the two sums that the twists
        are made of."""
        cp, np = self.cp, self.np
        flat = cp.asarray(np.ascontiguousarray(places, dtype=np.float64).reshape(-1))
        count = flat.size // 9
        out = cp.zeros(10 * count, dtype=cp.float64)
        self._launch("flow_pull_of_molecules", count, flat, np.uint64(count), self._gas(1), out)
        return cp.asnumpy(out).reshape(-1, 10)

    def paths_of_molecules(self, states, energies, budget=-1):
        """Paths from where they are given, each with the energy that its
        steps are taken from: where they end, and their steps (under
        nothing for one that is not at its end)."""
        cp, np = self.cp, self.np
        flat = cp.asarray(np.ascontiguousarray(states, dtype=np.float64).reshape(-1))
        count = flat.size // 18
        given = cp.asarray(np.ascontiguousarray(energies, dtype=np.float64))
        steps = cp.zeros(count, dtype=cp.int32)
        self._launch(
            "flow_paths_of_molecules", count, flat, given, np.uint64(count), self._gas(1),
            np.int32(budget), steps,
        )
        return cp.asnumpy(flat).reshape(-1, 18), cp.asnumpy(steps)

    def pairs_of_molecules(self, pairs):
        """The particles 2p and 2p + 1 as the pair p, each put to the test
        and made if it passes: the steps of each path, nothing for a pair
        that was turned down."""
        cp, np = self.cp, self.np
        steps = cp.zeros(pairs, dtype=cp.int32)
        self._launch(
            "flow_pairs_of_molecules", pairs, self.velocities, self.kinds, np.uint64(pairs),
            np.uint32(self.k0), np.uint32(self.k1), self._gas(1), steps,
        )
        return cp.asnumpy(steps)

    def cells_looked_at(self):
        return self.cp.asnumpy(self.of_the_cells).tolist(), self.cp.asnumpy(self.held).tolist()
