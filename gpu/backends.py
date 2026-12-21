"""Where the kernels run: a graphics processor, or the processor of a laptop.

Both hold the velocities of all the particles and do the same things to
them, by the same functions of kernels.h. `Gpu` runs them as CUDA kernels
through CuPy. `Cpu` runs them one element after another from a library
that this file builds with the C compiler; it needs nothing but Python and
is for checking, not for timing.
"""

import collections
import ctypes
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
UNCLAIMED = 0xFFFFFFFF
MASK = (1 << 64) - 1


# A way to gather the pairs of a batch of Bird's scheme: those that the
# test of a gas turns down are taken out before the others are made
# (flow_kernels.h).
TESTED = 2


def splitmix(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)


def bits_for(particles):
    """The bits of the smallest power of two that holds a cell, two at the
    least, since the order of a cell is made of two halves."""
    return max(2, (particles - 1).bit_length())


def measured(sums, particles):
    """What is followed, from the sums of the particles."""
    mean = [s / particles for s in sums]
    anisotropy = mean[3] - 0.5 * mean[4]
    heat_flux = 0.5 * mean[5]
    return {
        "velocity": mean[0:3],
        "energy": mean[3] + mean[4],
        "anisotropy": anisotropy,
        "heat_flux": heat_flux,
        "fourth_moment": mean[6],
        # The scatter of each mean, as if the particles were independent.
        "scatter_of_the_anisotropy": (max(mean[7] - anisotropy**2, 0.0) / particles) ** 0.5,
        "scatter_of_the_heat_flux": (max(mean[8] - heat_flux**2, 0.0) / particles) ** 0.5,
    }


class Backend:
    """What both backends do with their kernels."""

    def start(self, seed):
        """The gas at its start, brought to rest."""
        self.k0 = seed & 0xFFFFFFFF
        self.k1 = (seed >> 32) & 0xFFFFFFFF
        self._start()
        velocity = self.measure()["velocity"]
        self._shift(velocity)

    def measure(self):
        return measured(self._sums(), self.particles)


# ---------------------------------------------------------------- laptop


def _library(source="cpu_backend.c", defined=()):
    """Builds the library of one of the C files of this folder, with the
    first system kit that the linker takes. `defined` are the names that
    the kernels are compiled with (kernels.h): each set of them is a
    library of its own."""
    tag = "".join("_" + name.lower() for name in defined)
    out = os.path.join(tempfile.gettempdir(), "libhdsmc_%s%s_%d.so" % (source[:-2], tag, os.getuid()))
    read = [os.path.join(HERE, name) for name in os.listdir(HERE) if name.endswith((".c", ".h"))]
    if os.path.exists(out) and all(os.path.getmtime(out) > os.path.getmtime(s) for s in read):
        return out
    base = ["cc", "-O2", "-shared", "-fPIC"] + ["-D" + name for name in defined]
    base += ["-o", out, os.path.join(HERE, source), "-lm"]
    attempts = [base]
    kits = "/Library/Developer/CommandLineTools/SDKs"
    if os.path.isdir(kits):
        for kit in sorted(os.listdir(kits), reverse=True):
            attempts.append(base + ["-isysroot", os.path.join(kits, kit)])
    last = None
    for command in attempts:
        last = subprocess.run(command, capture_output=True, text=True)
        if last.returncode == 0:
            return out
    raise RuntimeError("the C compiler could not build the kernels:\n" + last.stderr)


class Cpu(Backend):
    name = "cpu"
    SOURCE = "cpu_backend.c"

    # The numbers of a particle (kernels.h): three, its velocity.
    width = 3

    def __init__(self, particles):
        self.particles = particles
        self.lib = ctypes.CDLL(_library(self.SOURCE))
        self.lib.k_make.restype = ctypes.c_uint64
        self.velocities = (ctypes.c_double * (self.width * particles))()
        self._bird = None

    @staticmethod
    def _u64(x):
        return ctypes.c_uint64(x)

    @staticmethod
    def _u32(x):
        return ctypes.c_uint32(x)

    def _start(self):
        self.lib.k_start(self.velocities, self._u64(self.particles), self._u32(self.k0), self._u32(self.k1))

    def _shift(self, by):
        self.lib.k_shift(self.velocities, self._u64(self.particles), *[ctypes.c_double(x) for x in by])

    def _sums(self):
        stretches = min(self.particles, 4096)
        out = (ctypes.c_double * (9 * stretches))()
        self.lib.k_sums(self.velocities, self._u64(self.particles), self._u64(stretches), out)
        return [sum(out[i::9]) for i in range(9)]

    def wait(self):
        pass

    def copy(self):
        return bytes(self.velocities)

    def same_as(self, copy):
        return bytes(self.velocities) == copy

    def put_back(self, copy):
        ctypes.memmove(self.velocities, copy, len(copy))

    def tables(self, rounds):
        """The runs of some rounds as the kernel reads them: for each
        round, how many runs, the pairs before each run, where each run
        begins in the two groups, and the pairs of the round."""
        out = []
        for runs in rounds:
            count = len(runs)
            starts = (ctypes.c_uint64 * count)()
            from_a = (ctypes.c_uint64 * count)()
            from_b = (ctypes.c_uint64 * count)()
            pairs = 0
            for i, run in enumerate(runs):
                starts[i], from_a[i], from_b[i] = pairs, run[0], run[1]
                pairs += run[2]
            out.append((count, starts, from_a, from_b, pairs))
        return out

    def round(self, runs, cells, per_cell, key, step, what, cost):
        count, starts, from_a, from_b, pairs = runs
        if pairs == 0:
            return
        self.lib.k_round(
            self.velocities, self._u64(cells * pairs), self._u64(pairs), self._u64(per_cell),
            self._u32(bits_for(per_cell)), self._u64(key), ctypes.c_int(count), starts, from_a,
            from_b, self._u32(self.k0), self._u32(self.k1), self._u32(step), self._u32(what),
            ctypes.c_int(cost),
        )

    def cells_of_bird(self, pairs, cells, per_cell, step, cost):
        if pairs == 0:
            return
        self.lib.k_cells_of_bird(
            self.velocities, self._u64(cells), self._u64(pairs), self._u64(per_cell),
            self._u32(self.k0), self._u32(self.k1), self._u32(step), ctypes.c_int(cost),
        )

    def bird_in_batches(self, pairs, cells, per_cell, step, cost, sift=True, blind=0, gather=False, clock=None):
        """Bird's scheme with its pairs in batches. Returns the pairs of
        each batch, as the graphics processor does it (see `Gpu`)."""
        total = pairs * cells
        if total == 0:
            return []
        first, second, made, held_by = self._tables_of_bird(total)
        self.lib.k_pairs_of_bird(
            self._u64(total), self._u64(pairs), self._u64(per_cell), self._u32(self.k0),
            self._u32(self.k1), self._u32(step), first, second,
        )
        return self._batches(total, step, cost, sift, blind, gather)

    def _tables_of_bird(self, total):
        """The two particles of each pair, whether it is made, and which
        pair holds each particle; no pair is made yet."""
        if self._bird is None or len(self._bird[0]) < total:
            self._bird = (
                (ctypes.c_uint32 * total)(), (ctypes.c_uint32 * total)(),
                (ctypes.c_ubyte * total)(), (ctypes.c_uint32 * self.particles)(),
            )
            ctypes.memset(self._bird[3], 0xFF, 4 * self.particles)
        ctypes.memset(self._bird[2], 0, total)
        return self._bird

    def _batches(self, total, step, cost, sift, blind, gather, clock=None):
        """Makes the pairs that are drawn, in batches."""
        first, second, made, held_by = self._bird
        batches = []
        left = None
        remaining = total
        done = 0
        while remaining:
            some = left is not None
            threads = len(left) if some else total
            pointer = left if some else None
            self.lib.k_claim(self._u64(threads), ctypes.c_int(some), pointer, made, first, second, held_by)
            if gather:
                self.lib.k_mark(self._u64(threads), ctypes.c_int(some), pointer, made, first, second, held_by)
                if gather == TESTED:
                    self._turn_down(threads, some, pointer, step, cost)
                source = left if some else range(total)
                marked = [p for p in source if made[p] == 2]
                kept = [p for p in source if made[p] == 0]
                self._make_the_marked(marked, step, cost)
                left = (ctypes.c_longlong * len(kept))(*kept)
                batches.append(len(marked))
                remaining = len(kept)
                continue
            done += self._make_the_held(threads, some, pointer, step, cost)
            if blind > 1:
                blind -= 1
                continue
            batches.append(done)
            remaining -= done
            done = 0
            if sift and remaining:
                source = left if some else range(total)
                kept = [p for p in source if not made[p]]
                left = (ctypes.c_longlong * len(kept))(*kept)
        return batches

    def _make_the_held(self, threads, some, pointer, step, cost):
        first, second, made, held_by = self._bird
        return self.lib.k_make(
            self.velocities, self._u64(threads), ctypes.c_int(some), pointer, made, first,
            second, held_by, self._u32(self.k0), self._u32(self.k1), self._u32(step),
            ctypes.c_int(cost),
        )

    def _make_the_marked(self, marked, step, cost):
        first, second, made, held_by = self._bird
        self.lib.k_marked(
            self.velocities, self._u64(len(marked)), (ctypes.c_longlong * len(marked))(*marked),
            made, first, second, self._u32(self.k0), self._u32(self.k1), self._u32(step),
            ctypes.c_int(cost),
        )

    def nothing_is_held(self):
        if self._bird is None:
            return True
        return all(x == UNCLAIMED for x in self._bird[3])

    def philox(self, counter, key):
        out = (ctypes.c_uint32 * 4)()
        self.lib.k_philox(*[self._u32(x) for x in counter], *[self._u32(x) for x in key], out)
        return list(out)

    def order(self, particles, key):
        out = (ctypes.c_uint64 * particles)()
        self.lib.k_order(self._u64(particles), self._u32(bits_for(particles)), self._u64(key), out)
        return list(out)


    def orders(self, samples, particles, places, how):
        """The tally of what `places` hold over `samples` orders: how often
        each answer of `places_of_an_order` came."""
        out = (ctypes.c_uint64 * samples)()
        self.lib.k_orders(
            self._u64(samples), self._u64(particles), self._u32(bits_for(particles)),
            *[self._u64(p) for p in places], ctypes.c_int(how), out,
        )
        return list(collections.Counter(out).values())


# ------------------------------------------------------- graphics processor


class Gpu(Backend):
    name = "gpu"
    BLOCK = 256
    SOURCES = ("kernels.h", "kernels_cuda.cu")
    KERNELS = (
        "start", "shift", "sums", "round", "cells_of_bird", "pairs_of_bird", "claim", "make",
        "mark", "marked", "philox", "order", "orders",
    )
    # The kernels that are there only where a name is defined.
    MORE_KERNELS = {}
    # The numbers of a particle (kernels.h): three, its velocity.
    width = 3

    def __init__(self, particles):
        import cupy
        import numpy

        self.cp = cupy
        self.np = numpy
        self.particles = particles
        self._built = {}
        self.build()
        self.velocities = cupy.empty(self.width * particles, dtype=cupy.float64)
        self._bird = None
        self._nothing = cupy.zeros(1, dtype=cupy.int64)

    def build(self, *defined):
        """The kernels, compiled with those names defined, or as they were
        compiled before."""
        if defined not in self._built:
            source = "".join("#define %s 1\n" % name for name in ("HDSMC_CUDA",) + defined)
            for name in self.SOURCES:
                with open(os.path.join(HERE, name)) as f:
                    source += f.read()
            module = self.cp.RawModule(code=source, options=("--std=c++14",))
            names = self.KERNELS + tuple(k for name in defined for k in self.MORE_KERNELS.get(name, ()))
            self._built[defined] = {name: module.get_function("k_" + name) for name in names}
        self.k = self._built[defined]

    def _launch(self, name, threads, *args):
        grid = (int(threads) + self.BLOCK - 1) // self.BLOCK
        self.k[name]((grid,), (self.BLOCK,), args)

    def _start(self):
        u32, u64 = self.np.uint32, self.np.uint64
        self._launch("start", self.particles, self.velocities, u64(self.particles), u32(self.k0), u32(self.k1))

    def _shift(self, by):
        f = self.np.float64
        self._launch(
            "shift", self.particles, self.velocities, self.np.uint64(self.particles), f(by[0]), f(by[1]), f(by[2])
        )

    def _sums(self):
        stretches = min(self.particles, 1 << 16)
        out = self.cp.empty(9 * stretches, dtype=self.cp.float64)
        u64 = self.np.uint64
        self._launch("sums", stretches, self.velocities, u64(self.particles), u64(stretches), out)
        return [float(x) for x in self.cp.asnumpy(out).reshape(-1, 9).sum(axis=0)]

    def wait(self):
        self.cp.cuda.Stream.null.synchronize()

    def copy(self):
        return self.velocities.copy()

    def same_as(self, copy):
        return bool(self.cp.array_equal(self.velocities, copy))

    def put_back(self, copy):
        self.velocities[...] = copy

    def tables(self, rounds):
        """The runs of some rounds as the kernel reads them, sent to the
        graphics processor as one table."""
        flat = [[], [], []]
        cut = []
        for runs in rounds:
            pairs = 0
            begins = len(flat[0])
            for run in runs:
                flat[0].append(pairs)
                flat[1].append(run[0])
                flat[2].append(run[1])
                pairs += run[2]
            if not runs:
                for column in flat:
                    column.append(0)
            cut.append((len(runs), begins, len(flat[0]), pairs))
        table = self.cp.asarray(self.np.array(flat, dtype=self.np.uint64))
        return [
            (count, table[0, begins:ends], table[1, begins:ends], table[2, begins:ends], pairs)
            for count, begins, ends, pairs in cut
        ]

    def round(self, runs, cells, per_cell, key, step, what, cost):
        count, starts, from_a, from_b, pairs = runs
        if pairs == 0:
            return
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        threads = cells * pairs
        self._launch(
            "round", threads, self.velocities, u64(threads), u64(pairs), u64(per_cell),
            u32(bits_for(per_cell)), u64(key), i32(count), starts, from_a, from_b, u32(self.k0),
            u32(self.k1), u32(step), u32(what), i32(cost),
        )

    def cells_of_bird(self, pairs, cells, per_cell, step, cost):
        if pairs == 0:
            return
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        self._launch(
            "cells_of_bird", cells, self.velocities, u64(cells), u64(pairs), u64(per_cell),
            u32(self.k0), u32(self.k1), u32(step), i32(cost),
        )

    def bird_in_batches(self, pairs, cells, per_cell, step, cost, sift=True, blind=0, gather=False, clock=None):
        """Bird's scheme with its pairs in batches. Returns the pairs of
        each batch.

        There are four ways to go about it, which leave the same gas, and
        the fastest is found by trying. With `sift`, the pairs not yet made
        are sifted out after each batch, so that the next goes through them
        alone; without it, every batch goes through all the pairs, and
        those made are only counted. With `blind`, that many batches are
        made first with no look at what is left, since each look holds up
        the processor; they are then returned as one. With `gather`, the
        pairs that a batch is to make are gathered before they are made, so
        that no thread waits beside one that makes a collision, which pays
        when a collision costs much.

        `clock`, for the profile of a step, is called with the name of each
        part after it is done."""
        cp = self.cp
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        total = pairs * cells
        if total == 0:
            return []
        first, second, made, held_by = self._tables_of_bird(total)
        self._launch(
            "pairs_of_bird", total, u64(total), u64(pairs), u64(per_cell), u32(self.k0),
            u32(self.k1), u32(step), first, second,
        )
        if clock:
            clock("draw")
        return self._batches(total, step, cost, sift, blind, gather, clock)

    def _tables_of_bird(self, total):
        """The two particles of each pair, whether it is made, and which
        pair holds each particle; no pair is made yet."""
        cp = self.cp
        if self._bird is None or self._bird[0].size < total:
            held_by = None if self._bird is None else self._bird[3]
            self._bird = None
            room = total + total // 8 + 1024
            if held_by is None:
                held_by = cp.full(self.particles, UNCLAIMED, dtype=cp.uint32)
            self._bird = (
                cp.empty(room, dtype=cp.uint32), cp.empty(room, dtype=cp.uint32),
                cp.empty(room, dtype=cp.uint8), held_by,
            )
        self._bird[2][:total] = 0
        return self._bird

    def _batches(self, total, step, cost, sift, blind, gather, clock=None):
        """Makes the pairs that are drawn, in batches."""
        cp = self.cp
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        first, second, made, held_by = self._bird
        batches = []
        left = None
        remaining = total
        while remaining:
            some = left is not None
            threads = int(left.size) if some else total
            pointer = left if some else self._nothing
            self._launch("claim", threads, u64(threads), i32(some), pointer, made, first, second, held_by)
            if clock:
                clock("claim")
            if gather:
                self._launch("mark", threads, u64(threads), i32(some), pointer, made, first, second, held_by)
                if gather == TESTED:
                    self._turn_down(threads, some, pointer, step, cost)
                state = made[left] if some else made[:total]
                marked = cp.flatnonzero(state == 2)
                kept = cp.flatnonzero(state == 0)
                if some:
                    marked = left[marked]
                    kept = left[kept]
                left = kept
                if clock:
                    clock("sift")
                if marked.size:
                    self._make_the_marked(marked, step, cost)
                if clock:
                    clock("collide")
                batches.append(int(marked.size))
                remaining = int(left.size)
                continue
            self._make_the_held(threads, some, pointer, step, cost)
            if clock:
                clock("collide")
            if blind > 1:
                blind -= 1
                continue
            if sift:
                if some:
                    left = left[made[left] == 0]
                else:
                    left = cp.flatnonzero(made[:total] == 0)
                now = int(left.size)
            else:
                now = total - int(cp.count_nonzero(made[:total]))
            if clock:
                clock("sift")
            batches.append(remaining - now)
            remaining = now
        return batches

    def _make_the_held(self, threads, some, pointer, step, cost):
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        first, second, made, held_by = self._bird
        self._launch(
            "make", threads, self.velocities, u64(threads), i32(some), pointer, made, first,
            second, held_by, u32(self.k0), u32(self.k1), u32(step), i32(cost),
        )

    def _make_the_marked(self, marked, step, cost):
        u32, u64, i32 = self.np.uint32, self.np.uint64, self.np.int32
        first, second, made, held_by = self._bird
        self._launch(
            "marked", int(marked.size), self.velocities, u64(int(marked.size)), marked,
            made, first, second, u32(self.k0), u32(self.k1), u32(step), i32(cost),
        )

    def nothing_is_held(self):
        if self._bird is None:
            return True
        return int(self._bird[3].min()) == UNCLAIMED

    def philox(self, counter, key):
        out = self.cp.zeros(4, dtype=self.cp.uint32)
        u32 = self.np.uint32
        self._launch("philox", 1, *[u32(x) for x in counter], *[u32(x) for x in key], out)
        return [int(x) for x in out]

    def order(self, particles, key):
        out = self.cp.empty(particles, dtype=self.cp.uint64)
        self._launch(
            "order", particles, self.np.uint64(particles), self.np.uint32(bits_for(particles)),
            self.np.uint64(key), out,
        )
        return out

    def orders(self, samples, particles, places, how):
        out = self.cp.empty(samples, dtype=self.cp.uint64)
        u64 = self.np.uint64
        self._launch(
            "orders", samples, u64(samples), u64(particles), self.np.uint32(bits_for(particles)),
            u64(places[0]), u64(places[1]), u64(places[2]), self.np.int32(how), out,
        )
        counts = self.cp.unique(out, return_counts=True)[1]
        return [int(x) for x in self.cp.asnumpy(counts)]

    def memory(self):
        free, total = self.cp.cuda.Device().mem_info
        return {"free": int(free), "total": int(total)}
