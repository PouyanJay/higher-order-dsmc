"""The matrix of runs of argon at Mach 10 past a cylinder (stream.py), for
the comparison with the flow that Lofthouse (2008) published.

  C1, the flow:   the density that the thesis labels 0.05, with every
                  scheme at one step, each in as few parts as the densest
                  cells leave it: the drag, the heating, the curves along
                  the wall and the pictures;
  C2, finer:      the same with the cells, the step and the particles
                  finer and coarser, in the third order, and with the
                  circle that is followed half as wide again, for what
                  they leave;
  C3, denser:     the label 0.01, for Bird's scheme, Nanbu's and the third
                  order;
  C4, rarer:      the label 0.25, for the same three;
  C5, the step:   the label 0.05 with steps two and four times as long;
  C6, the size:   the label 0.05 with four and sixteen times the
                  particles, at the step and at four times it, for the
                  time that a step takes.

The gas is that of the thesis, variable hard spheres. The collisions are
not followed along their path here: the pairs of every cell are counted for
the fastest of the whole flow, and atoms that meet within 2.5 diameters
meet so often that the cold dense cells at the wall would ask a hundred
pairs for each that they make.

A run settles for `settle` units of time and is added up over `time` more,
in ten stretches, whose scatter is the error of the mean. One in which the
way of making the collisions is tried has it tried twice: when half of the
settling is over, and at the end of it.
"""

import math
import time

import flow
import stream
from flow_experiment import _counted, _name_of, _timed, fastest_way

STRETCHES = 10
# The collision fraction of a step of 0.01 in the densest cells, by the
# bound of the gas, as a first set of runs gave it.
DENSEST = {0.25: 1.15, 0.05: 1.55, 0.01: 2.0}


def in_parts(name, zeta):
    """The contestant in the fewest parts that the densest cells leave it,
    with the room of 1.2 times to the longest of its order."""
    if name.startswith("bird"):
        return name
    which, _ = flow.what_it_is(name)
    parts = int(math.ceil(1.2 * zeta / flow.longest_part(which) - 1e-9))
    return name if parts <= 1 else "%s-%d" % (name, parts)


def gap_of(run):
    other = {}
    if run.get("wider", 1.0) != 1.0:
        # The circle moves out and the cells at the wall stay as thin.
        how, by = stream.LAID_OUT[run["label"]], run["wider"]
        stretch = how["stretch"] + math.log(by)
        other = dict(front=by * how["front"], rear=by * how["rear"], stretch=stretch, across=int(round(how["across"] * stretch / how["stretch"])))
    return stream.lofthouse(
        run["label"], run["started"], run["finer"], time_step=run["time_step"], room=run.get("room", 1.6), **other,
    )


def matrix(fewer=1):
    runs = []

    def add(block, label, name, started, finer=1.0, longer=1.0, settle=60.0, time=100.0, **more):
        step = stream.LAID_OUT[label]["time_step"] / finer * longer
        zeta = DENSEST[label] * step / 0.01
        run = {
            "block": block, "what": "stream", "flow": "stream", "contestant": in_parts(name, zeta), "label": label,
            "gas": "vhs-0.734", "finer": finer, "time_step": step, "zeta": zeta, "started": int(started / fewer), "cost": 1,
            "seeds": 1, "settle": settle, "time": time, "long_step": True,
        }
        run.update(more)
        gap = gap_of(run)
        run.update({
            "particles": gap.particles, "cells": gap.cells, "per_cell": int(round(gap.per_cell)), "copies": 1,
            "gas_of_the_flow": gap.gas.name,
        })
        runs.append(run)

    every = ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3", "stages-3")
    three = ("bird-batches", "nanbu", "hdsmc-3")
    for name in every:
        add("C1", 0.05, name, 1.2e7, pictures=True, seeds=4)
    for finer, started in ((0.5, 1.2e7), (0.71, 1.2e7), (1.41, 2.4e7), (1.0, 3e6), (1.0, 4.8e7)):
        add("C2", 0.05, "hdsmc-3", started, finer=finer)
    for label in (0.05, 0.25):
        add("C2", label, "hdsmc-3", 2.7e7, wider=1.5)
    for name in three:
        add("C3", 0.01, name, 4e7, settle=240.0, time=160.0, pictures=True)
    for name in three:
        add("C4", 0.25, name, 1.2e7, settle=30.0, time=100.0, pictures=True)
    for longer in (2.0, 4.0):
        for name in three:
            add("C5", 0.05, name, 1.2e7, longer=longer, pictures=True, seeds=4)
    for started in (4.8e7, 1.92e8):
        for longer in (1.0, 4.0):
            for name in ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"):
                add("C6", 0.05, name, started, longer=longer, settle=40.0, time=30.0)
    # How long the wake takes to fill at the highest density: as long as the
    # runs of SPARTA settled, and twice as long as C3.
    for settle, time in ((146.0, 80.0), (480.0, 160.0)):
        add("C7", 0.01, "bird-batches", 4e7, settle=settle, time=time)
    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    return runs


def a_stream(backend, run, seed=1):
    gap = gap_of(run)
    f = flow.Flow(backend, gap, run["contestant"], cost=1, seed=seed)
    out = dict(run)
    out["seed"] = seed
    ways = []

    def again():
        way, tried = fastest_way(backend, f, run, seed)
        if way is not None:
            ways.append(_name_of(way))
            out["ways"] = tried

    most = 0

    def through(units):
        nonlocal most
        for k in range(int(round(units / gap.time_step))):
            f.step()
            if k % 200 == 0:
                most = max(most, backend.inside())
                if most + gap.candidates > gap.particles:
                    raise RuntimeError("the store of the stream is empty")

    began = time.perf_counter()
    through(0.5 * run["settle"])
    again()
    through(0.5 * run["settle"])
    again()
    times = [_timed(backend, f) for _ in range(60)]
    wholes = sorted(a + b for a, b in times)
    out["seconds_per_step"] = wholes[len(wholes) // 2]
    out["seconds_of_the_collisions"] = sorted(b for _, b in times)[len(times) // 2]
    out["way"] = ways[-1] if ways else "one thread to a cell"

    steps = max(STRETCHES, int(round(run["time"] / gap.time_step)))
    each = steps // STRETCHES
    wall = cells = None
    looks = 0
    drags, heats, fronts = [], [], []
    every = 2
    before = f.counted()
    for _ in range(STRETCHES):
        done = stream.follow(f, 0, each, every=every)
        drags.append(done.drag_coefficient())
        heats.append([q for _, _, _, q in done.coefficients()])
        fronts.append(done.heat_at_the_front() / (0.5 * gap.speed**3))
        wall = flow.added(wall, done.wall)
        cells = flow.added(cells, done.cells)
        looks += done.looks
        most = max(most, backend.inside())
    whole = stream.Flowed(gap, wall, cells, each * STRETCHES, looks)
    after = f.counted()

    def mean_and_error(values):
        n = len(values)
        mean = sum(values) / n
        return mean, math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1) / n)

    _, drag, heat = stream.PUBLISHED[run["label"]]
    out["steps"] = f.steps
    out["steps_added_up"] = each * STRETCHES
    out["inside"] = most
    out["drag_coefficient"], out["its_error"] = mean_and_error(drags)
    out["heat_at_the_front"], out["error_of_the_heat"] = mean_and_error(fronts)
    out["drag_over_the_published"] = whole.drag() * gap.units.force / drag
    out["heat_over_the_published"] = whole.heat_at_the_front() * gap.units.heat / heat
    out["wall_of"] = ["degrees from the front", "pressure", "friction", "heat"]
    out["wall"] = [[round(x, 6) for x in row] for row in whole.coefficients()]
    out["longest_fraction"], out["fraction_of_the_top"] = whole.longest_fractions()
    made = max(after["collisions"] - before["collisions"], 1.0)
    out["collisions_per_step"] = made / (each * STRETCHES)
    out["over_the_longest_step"] = (after["over_the_longest_step"] - before["over_the_longest_step"]) / made
    out["not_made"] = (after["not_made"] - before["not_made"]) / made
    out["seconds_in_all"] = time.perf_counter() - began
    if run.get("pictures"):
        out["field_of"] = list(stream.FIELD)
        out["laid_out"] = dict(stream.LAID_OUT[run["label"]], across=gap.layers, along=gap.along)
        out["field"] = [[None if x is None else float("%.5g" % x) for x in row[2:]] for row in whole.field()]
    _counted(f, out)
    return out


def said_of(result):
    return "drag %.4f of the published (error %.4f), heat at the front %.4f (%.4f), %.2f ms a step, densest fraction %.2f, %.1e over the longest" % (
        result["drag_over_the_published"], result["its_error"] / result["drag_coefficient"],
        result["heat_over_the_published"], result["error_of_the_heat"] / result["heat_at_the_front"],
        1000.0 * result["seconds_per_step"], result["longest_fraction"], result["over_the_longest_step"])


if __name__ == "__main__":
    import sys

    for run in matrix(int(sys.argv[1]) if len(sys.argv) > 1 else 1):
        print(run["id"], run["contestant"], run["label"], run["gas"], "%.1e particles, %d cells, %.0f a cell, %d steps" % (
            run["particles"], run["cells"], run["per_cell"], (run["settle"] + run["time"]) / run["time_step"]))
