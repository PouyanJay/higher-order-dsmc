"""The runs of the experiment, and how one run is made.

A run is one contestant on one gas: so many particles in so many cells, a
collision fraction `zeta`, a cost of one collision. Five blocks of runs
each turn one dial:

  A, size:     one cell, a cheap collision, a million to a billion
               particles, three collision fractions;
  B, layout:   a hundred million particles in 100, 10 000 and a million
               cells (the one cell is in A);
  C, cost:     one cell at the collision fraction 0.5, a collision of 1,
               100 and 10 000 turns, in a small cell and a large one;
  D, accuracy: one cell of a billion particles taken to the same time by
               the orders 1 to 5, each at five lengths of step, by Nanbu's
               scheme at four shorter steps, and by Bird's scheme;
  E, card:     three gases of A and C on a second graphics processor;
  K, stages:   the orders 2 and 3 of H-DSMC beside the same orders made of
               Nanbu's steps by the stages of Runge and Kutta (layout.py):
               one cell of a billion particles taken to the same time at
               the same steps, and the stages at the longer steps that
               they alone take;
  L, stages:   the same four timed as in A, with Bird's scheme.

A run of the blocks A, B, C, E and L starts the gas, takes two steps that are
not timed, and then times three sets of twenty steps, each step on its own,
the graphics processor waited for at the end of each. A step that is slow
is timed fewer times, so that a run stays within its budget. After each of
the first steps the stress and the heat flux of the gas are measured (out
of the timed part), up to the time of two mean collision times, so that
every time comes with the error of the gas that it was the time of.
"""

import math
import time

from layout import left_by_a_step
from schemes import WAYS_OF_THE_BATCHES, contestant

# Nanbu's scheme in 160 shorter steps is as near the Boltzmann equation, at
# the collision fraction 0.5, as H-DSMC of the third order in one: it is
# what the third order is to be held against at equal error.
SEVEN = ("bird-cells", "bird-batches", "nanbu", "nanbu-16", "nanbu-160", "hdsmc-2", "hdsmc-3")
THE_TIME = 2.0


def matrix():
    """Every run of the experiment, block by block."""
    runs = []

    def add(block, name, particles, cells, zeta, cost, **more):
        run = {
            "block": block,
            "contestant": name,
            "particles": particles,
            "cells": cells,
            "zeta": zeta,
            "cost": cost,
        }
        run.update(more)
        runs.append(run)

    for particles in (10**6, 10**7, 10**8, 10**9):
        for zeta in (0.1, 0.3, 0.5):
            for name in SEVEN:
                add("A", name, particles, 1, zeta, 1)
    for cells in (100, 10**4, 10**6):
        for name in SEVEN:
            add("B", name, 10**8, cells, 0.3, 1)
    for particles in (4 * 10**5, 4 * 10**7):
        for cost in (1, 100, 10**4):
            for name in SEVEN:
                add("C", name, particles, 1, 0.5, cost)
    for order in (1, 2, 3, 4, 5):
        for halvings in range(5):
            steps = (order + 1) * 2**halvings
            add("D", "hdsmc-%d" % order if order > 1 else "nanbu", 10**9, 1, THE_TIME / steps, 1, steps=steps)
    for steps in (64, 256, 1024, 4096):
        add("D", "nanbu", 10**9, 1, THE_TIME / steps, 1, steps=steps)
    add("D", "bird-batches", 10**9, 1, 0.5, 1, steps=4)
    for particles, cost in ((10**8, 1), (10**9, 1), (4 * 10**5, 10**4)):
        for name in SEVEN[1:]:
            add("E", name, particles, 1, 0.5, cost)
    for order, longer in ((2, (2,)), (3, (2, 3))):
        steps_of_both = [(order + 1) * 2**halvings for halvings in range(4 if order == 2 else 3)]
        for steps in longer:
            add("K", "stages-%d" % order, 10**9, 1, THE_TIME / steps, 1, steps=steps)
        for steps in steps_of_both:
            for kind in ("hdsmc", "stages"):
                add("K", "%s-%d" % (kind, order), 10**9, 1, THE_TIME / steps, 1, steps=steps)
    add("K", "bird-batches", 10**9, 1, 0.5, 1, steps=4)
    for particles in (10**6, 10**7, 10**8, 10**9):
        for zeta in (0.3, 0.5):
            for name in ("bird-batches", "hdsmc-2", "stages-2", "hdsmc-3", "stages-3"):
                add("L", name, particles, 1, zeta, 1)
    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    return runs


def expected(name, zeta, steps):
    """What a contestant is to leave of the stress and of the heat flux
    after `steps` steps, and what the Boltzmann equation leaves."""
    exact = (math.exp(-0.5 * zeta * steps), math.exp(-zeta * steps / 3.0))
    if name.startswith("bird"):
        return exact, exact
    if name.startswith("nanbu-"):
        parts = int(name[6:])
        scheme = tuple(left_by_a_step(1, zeta / parts, rate) ** (parts * steps) for rate in (0.5, 1.0 / 3.0))
    else:
        # The stages of an order leave of these what H-DSMC of it leaves.
        order = 1 if name == "nanbu" else int(name.split("-")[1])
        scheme = tuple(left_by_a_step(order, zeta, rate) ** steps for rate in (0.5, 1.0 / 3.0))
    return scheme, exact


def _timed(backend, scheme, index):
    backend.wait()
    began = time.perf_counter()
    scheme.step(index)
    backend.wait()
    return time.perf_counter() - began


def _profile(backend, scheme, index):
    """The parts of one step, the graphics processor waited for after
    each. The step is slower for the waiting; what counts is the shares."""
    parts = {}
    last = [0.0]

    def clock(part):
        backend.wait()
        now = time.perf_counter()
        parts[part] = parts.get(part, 0.0) + now - last[0]
        last[0] = now

    backend.wait()
    last[0] = time.perf_counter()
    scheme.step(index, clock)
    return parts


def _name_of(way):
    return "sift %s, blind %d, gather %s" % way


def fastest_batches(backend, run, seed):
    """Tries every way of making Bird's batches on the gas of a run, and
    gives the fastest, with the time of each. Bird's scheme is what the
    others are held against, so it is to be as fast as it can be made."""
    per_cell = run["particles"] // run["cells"]
    times = {}
    began = time.perf_counter()
    for way in WAYS_OF_THE_BATCHES:
        if times and time.perf_counter() - began > 30.0:
            # The ways are in the order of what they save when a collision
            # costs much, and a gas this slow is its collisions.
            break
        backend.start(seed)
        scheme = contestant("bird-batches", backend, run["cells"], per_cell, run["zeta"], run["cost"], seed, batches=way)
        scheme.prepare(3)
        _timed(backend, scheme, 0)
        best = min(_timed(backend, scheme, index) for index in (1, 2))
        times[_name_of(way)] = best
    ways = {_name_of(way): way for way in WAYS_OF_THE_BATCHES}
    chosen = min(times, key=times.get)
    return ways[chosen], times


def a_run(backend, run, seed=1, budget=30.0, slowest_step=15.0):
    """Makes one run on a backend that holds its particles."""
    out = dict(run)
    out["seed"] = seed
    name = run["contestant"]
    cells = run["cells"]
    per_cell = run["particles"] // cells
    zeta = run["zeta"]
    cost = run["cost"]
    accuracy = "steps" in run

    batches = (True, 0, False)
    if name == "bird-batches":
        batches, tried = fastest_batches(backend, run, seed)
        out["ways_of_the_batches"] = tried
        out["way_of_the_batches"] = _name_of(batches)

    if name == "bird-cells":
        # One thread makes the pairs of a cell in turn, so the time of a
        # step is as the pairs of a cell. If a step would take too long,
        # a part of it is timed, and the time of the whole is that of the
        # part times how many parts there are.
        pairs = int(0.5 * zeta * per_cell)
        part = min(pairs, max(1, pairs // 1000))
        backend.start(seed)
        backend.cells_of_bird(part, cells, per_cell, 0, cost)
        backend.wait()
        began = time.perf_counter()
        backend.cells_of_bird(part, cells, per_cell, 1, cost)
        backend.wait()
        guess = (time.perf_counter() - began) * pairs / part
        if part < pairs and guess > slowest_step:
            part = max(part, int(pairs * 5.0 / guess))
            times = []
            for index in (2, 3, 4):
                backend.wait()
                began = time.perf_counter()
                backend.cells_of_bird(part, cells, per_cell, index, cost)
                backend.wait()
                times.append((time.perf_counter() - began) * pairs / part)
            out["seconds_per_step"] = sorted(times)[1]
            out["sets"] = times
            out["timed_on_a_part"] = {"pairs_timed": part, "pairs_of_a_step": pairs}
            out["collisions_per_step"] = pairs * cells
            out["note"] = (
                "a part of a step was timed and the time of a step is that of the part times "
                "the parts; the gas of this contestant is that of bird-batches, bit for bit"
            )
            return out

    backend.start(seed)
    start = backend.measure()
    scheme = contestant(name, backend, cells, per_cell, zeta, cost, seed, batches=batches)

    if accuracy:
        steps = run["steps"]
        scheme.prepare(steps)
        times = [_timed(backend, scheme, index) for index in range(steps)]
        end = backend.measure()
        out["measured"] = [_against(name, zeta, steps, start, end, scheme)]
        out["seconds_per_step"] = sorted(times)[len(times) // 2]
        out["seconds_to_the_time"] = sum(times)
        out["collisions_per_step"] = scheme.collisions(steps - 1)
        out["host_seconds_per_step"] = scheme.host_seconds / steps
        return out

    to_the_time = int(round(THE_TIME / zeta))
    scheme.prepare(2)
    measured = []
    warm = []
    for index in range(2):
        warm.append(_timed(backend, scheme, index))
        measured.append(_against(name, zeta, index + 1, start, backend.measure(), scheme))
    each_set = max(2, min(20, int(budget / 3.0 / max(warm[1], 1e-9))))
    total = 2 + 3 * each_set
    scheme.prepare(total + 2)
    times = []
    for index in range(2, total):
        times.append(_timed(backend, scheme, index))
        if index < to_the_time:
            measured.append(_against(name, zeta, index + 1, start, backend.measure(), scheme))
    sets = [sum(times[i * each_set : (i + 1) * each_set]) / each_set for i in range(3)]
    out["measured"] = measured
    out["steps_of_a_set"] = each_set
    out["sets"] = sets
    out["seconds_per_step"] = sorted(times)[len(times) // 2]
    out["fastest_step"] = min(times)
    out["first_steps"] = warm
    out["collisions_per_step"] = scheme.collisions(total - 1)
    out["host_seconds_per_step"] = scheme.host_seconds / (total + 2)
    if hasattr(scheme, "last_batches"):
        out["batches"] = len(scheme.last_batches)
    parts = _profile(backend, scheme, total)
    whole = sum(parts.values())
    out["parts"] = {part: seconds / whole for part, seconds in parts.items()} if whole > 0 else {}
    return out


def _against(name, zeta, steps, start, now, contestant_of_the_run=None):
    scheme, exact = expected(name, zeta, steps)
    by_its_layout = None
    if hasattr(contestant_of_the_run, "leaves"):
        by_its_layout = [
            math.prod(l[r] for l in contestant_of_the_run.leaves[:steps]) for r in range(2)
        ]
    stress = now["anisotropy"] / start["anisotropy"]
    heat = now["heat_flux"] / start["heat_flux"]
    return {
        "steps": steps,
        "stress_left": stress,
        "heat_flux_left": heat,
        "scheme_leaves": scheme,
        "its_layout_leaves": by_its_layout,
        "boltzmann_leaves": exact,
        "scatter_of_the_stress": now["scatter_of_the_anisotropy"] / abs(start["anisotropy"]),
        "scatter_of_the_heat_flux": now["scatter_of_the_heat_flux"] / abs(start["heat_flux"]),
        "energy_kept": now["energy"] / start["energy"] - 1.0,
        # What the fourth moment began as and is, for what a scheme does
        # far from equilibrium, where the stress acts on it twice over.
        "fourth_moment": now["fourth_moment"],
        "at_the_start": [start["energy"], start["anisotropy"], start["fourth_moment"]],
    }


def some_runs(make_backend, runs, say=print, seeds=(1,), budget=30.0, done=None):
    """Makes the runs given, the gases of one size on one backend, and
    gives each as it is made to `done`."""
    results = []
    backend = None
    for run in sorted(runs, key=lambda r: r["particles"]):
        if backend is None or backend.particles != run["particles"]:
            backend = None
            backend = make_backend(run["particles"])
        for seed in seeds:
            began = time.perf_counter()
            result = a_run(backend, run, seed=seed, budget=budget)
            result["seconds_of_the_run"] = time.perf_counter() - began
            results.append(result)
            last = result["measured"][-1] if "measured" in result else None
            say(
                "%s seed %d  %-12s N %.0e cells %-7d zeta %.4f cost %-5d  %.3e s a step%s  (%.0f s)"
                % (
                    run["id"], seed, run["contestant"], run["particles"], run["cells"], run["zeta"], run["cost"],
                    result["seconds_per_step"],
                    "  stress %.6f, scheme %.6f, exact %.6f" % (last["stress_left"], last["scheme_leaves"][0], last["boltzmann_leaves"][0]) if last else "  (a part of a step)",
                    result["seconds_of_the_run"],
                )
            )
            if done:
                done(result)
    return results
