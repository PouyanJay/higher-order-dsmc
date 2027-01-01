"""The runs of the experiment on a flow, and how one run is made.

The first experiment (experiment.py) was of the collision step alone, in a
gas that does not move. Here a step is whole: flight, the ends of the gap,
the putting of the particles side by side cell by cell, and the collisions
of cells that hold what the flow gives them. The flows are three of the
solver's (flow.py). Seven blocks of runs each turn one dial:

  F1, the cells:    the sheared gas of a billion particles, and of a
                    hundred million, at the step 0.3, in cells of 50
                    particles to 5 million;
  F2, the step:     the same of a billion particles at the step 0.1 and at
                    the longest step a contestant takes of 0.4 and 0.5;
  F3, a small gas:  the same of ten million particles;
  F4, a flow that changes: the wall set in motion, taken to the time 100;
  F5, accuracy:     the shear wave of a hundred million particles, at four
                    steps, eight times each: the viscosity that each
                    contestant gives the gas, and the time it takes;
  F6, cost:         the sheared gas with a collision of 10 000 turns, with
                    a hundred thousand collisions a step and ten million;
  F7, a second card.

and one block that is a check and not a timing:

  V, the viscosity: the sheared gas as the solver's Test 5 has it, settled
                    and then measured, for the viscosity of each
                    contestant against the solver's own; and the same
                    with the walls at half their speed, to see what of
                    it is owed to the shear.

A contestant is run at a step only if the longest step of its cells is 1.2
times that step or more, which is the solver's rule: the cells of a flow
do not all hold the same number of particles, and the densest is to have
room. So the third order, whose longest step is 0.5, is run at 0.4 where
the others are run at 0.5.

A timing run starts the flow, finds the fastest way to make the collisions
of its contestant, takes ten steps that are not timed, and then times
three sets of twenty steps, each step on its own, with the card waited for
after the flight and the sorting and again after the collisions.
"""

import math
import time

import cylinders
import flow
import gases
from flow import (
    FLOWS, TESTED_BATCHES, WAYS_OF_THE_BATCHES, WAYS_OF_THE_FOLLOWED, WAYS_OF_THE_ROUNDS, BirdInAFlow,
    Flow, rounds_in_a_way,
)

# Every flow that a run can name: those between two planes, and those
# between two cylinders.
EVERY_FLOW = dict(FLOWS)
EVERY_FLOW.update({
    "beam": flow.beam_through_a_slab, "mix": flow.two_gases_left_to_mix,
    "adrift": lambda copies, per_cell, zeta: flow.two_gases_adrift(copies, 20, per_cell, zeta),
    "torque": cylinders.turning_cylinder, "vortices": cylinders.rings_of_vortices,
    "spin": cylinders.mixture_spun_up,
})


def gap_of(run):
    """The flow of a run. A run may name its gas, and the speed of what
    turns in it."""
    more = {}
    if "gas" in run:
        # A gas whose collisions are followed along their path may name
        # the stride of its paths.
        of_the_gas = {"stride": run["stride"]} if "stride" in run else {}
        # A gas of molecules that turn may name its temperature and how
        # far its force reaches.
        for key in ("kelvin", "reach"):
            if key in run:
                of_the_gas[key] = run[key]
        more["gas"] = gases.GASES[run["gas"]](**of_the_gas)
    if "speed" in run:
        more["speed"] = run["speed"]
    return EVERY_FLOW[run["flow"]](run["copies"], run["per_cell"], run["zeta"], **more)

SIX = ("bird-cells", "bird-batches", "nanbu", "nanbu-16", "hdsmc-2", "hdsmc-3")
ROOM_FOR_THE_DENSEST_CELL = 1.2
THE_TIME_OF_THE_WALL = 100.0
LOOKED_AT = (0.25, 0.5, 1.0)


def takes(name, zeta):
    return flow.longest_step(name) >= ROOM_FOR_THE_DENSEST_CELL * zeta * (1.0 - 1e-12)


def longest_of(name, steps=(0.5, 0.4)):
    """The longest of some steps that a contestant takes."""
    return next(zeta for zeta in steps if takes(name, zeta))


def matrix():
    """Every run of the experiment, block by block."""
    runs = []

    def add(block, what, which, name, copies, per_cell, zeta, cost=1, **more):
        gap = FLOWS[which](copies, per_cell, zeta)
        run = {
            "block": block, "what": what, "flow": which, "contestant": name, "copies": copies,
            "per_cell": per_cell, "zeta": zeta, "cost": cost, "particles": gap.particles,
            "cells": gap.cells,
        }
        run.update(more)
        runs.append(run)

    # 200 cells across the gap: a billion particles is 5 million to a cell.
    for whole in (5 * 10**6, 5 * 10**5):
        for per_cell in (50, 500, 5000, 50000, 500000, 5000000):
            if per_cell <= whole:
                for name in SIX:
                    add("F1", "timing", "shear", name, whole // per_cell, per_cell, 0.3)
    for per_cell in (500, 500000):
        for name in SIX:
            add("F2", "timing", "shear", name, 5 * 10**6 // per_cell, per_cell, 0.1)
            add("F2", "timing", "shear", name, 5 * 10**6 // per_cell, per_cell, longest_of(name), long_step=True)
    for per_cell in (500, 50000):
        for name in SIX:
            add("F3", "timing", "shear", name, 50000 // per_cell, per_cell, 0.3)
    # 350 cells along the gas over the wall.
    for whole in (2857142, 285714):
        for per_cell in (500, whole):
            for zeta in (0.1, 0.3, 0.5):
                for name in SIX:
                    if name == "bird-cells" and per_cell > 50000:
                        # One thread to a cell of this size takes hours, and
                        # its gas is that of the batches, bit for bit.
                        continue
                    at = zeta if takes(name, zeta) else longest_of(name)
                    add("F4", "wall", "wall", name, whole // per_cell, per_cell, at, long_step=zeta == 0.5)
    # 500 cells along the wave: a hundred million particles in one copy.
    for zeta in (0.1, 0.2, 0.3, 0.4):
        for name in SIX[1:]:
            add("F5", "wave", "wave", name, 1, 200000, zeta, seeds=8)
    for copies in (7, 700):
        for name in SIX:
            add("F6", "timing", "shear", name, copies, 500, 0.3, cost=10**4)
    for copies, per_cell in ((10000, 500), (1, 5000000), (20000, 500)):
        for name in SIX:
            add("F7", "timing", "shear", name, copies, per_cell, 0.3)
    for name in ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"):
        add("V", "viscosity", "shear", name, 1000, 500, 0.3, settle=600.0, time=400.0)
    # The same with the walls at half their speed, for four times as long.
    for name in ("bird-batches", "hdsmc-3"):
        add("V", "viscosity", "slow", name, 1000, 500, 0.3, settle=600.0, time=1600.0)
    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    return runs


def _now(backend):
    backend.wait()
    return time.perf_counter()


def _timed(backend, f):
    """One step: the seconds of its flight and sorting, and of its
    collisions."""
    marks = []
    began = _now(backend)
    f.step(between=lambda: marks.append(_now(backend)), after=lambda: marks.append(_now(backend)))
    ended = _now(backend)
    return marks[0] - began + ended - marks[1], marks[1] - marks[0]


def _profile(backend, f):
    """The parts of one step, the card waited for after each."""
    parts = {}
    last = [_now(backend)]

    def clock(part):
        now = _now(backend)
        parts[part] = parts.get(part, 0.0) + now - last[0]
        last[0] = now

    f.step(clock)
    whole = sum(parts.values())
    return {part: seconds / whole for part, seconds in parts.items()} if whole > 0 else {}


def _name_of(way):
    if isinstance(way, str):
        return way
    if way == TESTED_BATCHES:
        return "sift True, blind 0, gather the tested"
    return "sift %s, blind %d, gather %s" % way


def fastest_way(backend, f, run, seed):
    """Tries every way of making the collisions of a contestant on its
    flow as it stands, and leaves the flow with the fastest. The ways of a
    contestant leave the same gas, so the flow goes on through the trial."""
    name = run["contestant"]
    order, parts = flow.what_it_is(name)
    if name == "bird-cells":
        return None, {}
    # In a gas whose collisions are followed along their path, the pairs
    # can be put to the test before any is made.
    followed = hasattr(f.gap.gas, "well")
    if name == "bird-batches":
        # The tested batches come first: they are the fastest in a gas of
        # followed paths, and a trial that runs out of its seconds must
        # not leave them out.
        ways = ((TESTED_BATCHES,) if followed else ()) + WAYS_OF_THE_BATCHES
    else:
        # One thread to a cell of a million particles would take a second
        # a step, and need not be tried. Where the paths are followed it
        # takes 200 times as long as one thread to a pair in cells of
        # 50 000: with molecules, more than an hour a step.
        most = 5000 if followed else 200000
        ways = [way for way in WAYS_OF_THE_ROUNDS if way != "cells" or run["per_cell"] <= most]
        if followed:
            # First, for the same reason, and the longest budget of them
            # ahead: it is the fastest with ten million particles.
            ways = list(reversed(WAYS_OF_THE_FOLLOWED)) + ways
        if "ways" in run:
            ways = [way for way in ways if way.split()[0] in run["ways"]]
    times = {}
    began = time.perf_counter()
    for way in ways:
        # A run may name the seconds that its trial is given.
        if times and time.perf_counter() - began > run.get("trial", 60.0):
            break
        if name == "bird-batches":
            f.scheme = BirdInAFlow(backend, run["cost"], batches=way)
        else:
            f.scheme = rounds_in_a_way(backend, run["cost"], seed, order, parts, way, f.gap.gas)
        _timed(backend, f)
        times[way] = min(_timed(backend, f)[1] for _ in range(2))
    chosen = min(times, key=times.get)
    if name == "bird-batches":
        f.scheme = BirdInAFlow(backend, run["cost"], batches=chosen)
    else:
        f.scheme = rounds_in_a_way(backend, run["cost"], seed, order, parts, chosen, f.gap.gas)
    return chosen, {_name_of(way): seconds for way, seconds in times.items()}


def _started(backend, run, seed, afresh=False):
    """The flow of a run with the fastest way of its contestant. The trial
    of the ways takes a few steps of the flow; `afresh` starts the flow
    again after it, for a run that is measured from its start."""
    gap = gap_of(run)
    f = Flow(backend, gap, run["contestant"], cost=run["cost"], seed=seed)
    out = dict(run)
    out["seed"] = seed
    chosen, tried = fastest_way(backend, f, run, seed)
    if tried:
        out["way"] = _name_of(chosen)
        out["ways"] = tried
    backend.carried_at_the_most = backend.carried_in_all = 0
    if afresh:
        f = Flow(backend, gap, run["contestant"], cost=run["cost"], seed=seed, how=chosen)
    return gap, f, out


def _counted(f, out):
    if getattr(f.scheme, "by", "") == "unwaited":
        # The pairs that a round did not see to their end.
        out["carried_at_the_most"] = f.backend.carried_at_the_most
        out["carried_in_all"] = f.backend.carried_in_all
        out["budget"] = f.scheme.budget
    counted = f.counted()
    out["counted"] = counted
    if counted.get("steps_with_extra_substeps", 0):
        # The closed-form predictions use the named scheme's fixed count.
        out["fixed_step_predictions_are_nominal"] = True
    made = max(counted["collisions"], 1.0)
    out["counted_in_a_thousand"] = 1000.0 * (counted["not_made"] + counted["over_the_longest_step"]) / (made + counted["not_made"])
    out["collisions_per_step"] = counted["collisions"] / max(f.steps, 1)


def a_timing(backend, run, seed=1, budget=40.0, slowest=4.0):
    gap, f, out = _started(backend, run, seed)
    scale = 1.0
    if run["contestant"] == "bird-cells":
        # One thread makes the pairs of a cell in turn. Where a step would
        # take too long, each cell makes a part of its pairs, and the time
        # of the collisions is that of the part times the parts. The gas
        # is then not Bird's, and only the time is kept.
        pairs = 0.5 * gap.fraction * run["per_cell"]
        part = max(1, int(pairs // 500))
        f.scheme.most = part
        _timed(backend, f)
        guess = _timed(backend, f)[1] * pairs / part
        if part < pairs and guess > slowest:
            f.scheme.most = max(part, int(pairs * 2.0 / guess))
            scale = pairs / f.scheme.most
            out["timed_on_a_part"] = {"pairs_of_a_cell_timed": f.scheme.most, "pairs_of_a_cell": pairs}
        else:
            f.scheme.most = None
    warm = [_timed(backend, f) for _ in range(10)]
    a_step = warm[-1][0] + warm[-1][1]
    each = max(3, min(20, int(budget / 3.0 / max(a_step, 1e-9))))
    times = [_timed(backend, f) for _ in range(3 * each)]
    flights = sorted(t[0] for t in times)
    collisions = sorted(t[1] * scale for t in times)
    wholes = sorted(t[0] + t[1] * scale for t in times)
    middle = len(times) // 2
    out["steps_of_a_set"] = each
    out["sets"] = [sum(t[0] + t[1] * scale for t in times[i * each : (i + 1) * each]) / each for i in range(3)]
    out["seconds_per_step"] = wholes[middle]
    out["seconds_of_flight_and_sorting"] = flights[middle]
    out["seconds_of_the_collisions"] = collisions[middle]
    out["steps_before"] = f.steps - len(times)
    if scale == 1.0:
        _counted(f, out)
        out["parts"] = _profile(backend, f)
    if hasattr(f.scheme, "last_batches") and f.scheme.last_batches:
        out["batches"] = len(f.scheme.last_batches)
    sums = backend.sums()
    out["energy"] = flow.totals(sums)["energy"]
    return out


def a_wave(backend, run, seed=1):
    """The shear wave to its end: the viscosity, and the seconds."""
    gap, f, out = _started(backend, run, seed, afresh=True)
    began = f.steps
    wave = flow.Wave(gap, flow.height_of_the_wave(backend.sums(), gap))
    seconds = 0.0
    # The whole curve is kept, so that it can be held against another
    # scheme's, or fitted in another way, without the run made again.
    looks = [[began * gap.time_step, wave.start]]
    for step in range(began + 1, wave.steps + 1):
        flown, collided = _timed(backend, f)
        seconds += flown + collided
        if step % wave.every == 0:
            looks.append([step * gap.time_step, flow.height_of_the_wave(backend.sums(), gap)])
            wave.look(step, looks[-1][1])
    out["looks_of"], out["looks"] = ["time", "height"], looks
    out["fitted_from"] = wave.since
    out["viscosity"] = wave.viscosity()
    out["by_its_step"] = flow.viscosity_of_a_wave_by_the_step(run["contestant"], gap)
    out["steps"] = wave.steps
    out["seconds_per_step"] = seconds / (wave.steps - began)
    out["seconds_to_the_end"] = out["seconds_per_step"] * wave.steps
    _counted(f, out)
    return out


def a_wall(backend, run, seed=1):
    """The wall set in motion, to the time 100: the momentum that the wall
    has given the gas and the velocity of the gas at three times, and the
    seconds."""
    gap, f, out = _started(backend, run, seed, afresh=True)
    zeta = gap.time_step
    gas = gap.gas
    slip = flow.SLIPS[gas.name]
    factor = flow.coefficient_by_the_step(run["contestant"], zeta, 1.0 / gas.time_of_the_stress)
    looks = [max(1, int(round(part * THE_TIME_OF_THE_WALL / zeta))) for part in LOOKED_AT]
    began = f.steps
    seconds = 0.0
    out["looks"] = []
    for step in range(began + 1, looks[-1] + 1):
        flown, collided = _timed(backend, f)
        seconds += flown + collided
        if step in looks:
            at = step * zeta
            sums = backend.sums()
            closed = flow.momentum_over_a_sliding_wall(at, gas.viscosity, slip)
            out["looks"].append({
                "time": at,
                "momentum_over_the_closed_form": flow.momentum_of_the_gas(sums, gap) / closed,
                "by_its_step": flow.momentum_over_a_sliding_wall(at, gas.viscosity * factor, slip * factor) / closed,
                "velocity": flow.velocity_in_layers(sums, gap),
            })
    out["steps"] = looks[-1]
    out["seconds_per_step"] = seconds / (looks[-1] - began)
    out["seconds_to_the_end"] = out["seconds_per_step"] * looks[-1]
    out["viscosity_by_its_step"] = factor
    _counted(f, out)
    return out


def a_viscosity(backend, run, seed=1):
    """The sheared gas as the solver's Test 5 has it: settled, and then
    looked at twice in a mean collision time."""
    gap, f, out = _started(backend, run, seed)
    zeta = gap.time_step
    for _ in range(int(math.ceil(run["settle"] / zeta)) - f.steps):
        f.step()
    every = max(1, int(round(0.5 / zeta)))
    kept = {"after": None, "before": None}

    def before():
        kept["before"] = flow.added(kept["before"], backend.sums())

    looks = 0
    for step in range(max(1, int(round(run["time"] / zeta)))):
        if step % every == 0:
            f.step(between=before)
            kept["after"] = flow.added(kept["after"], backend.sums())
            looks += 1
        else:
            f.step()
    out["viscosity"] = flow.viscosity_of_the_sheared_gas(kept["after"], kept["before"], gap, looks)
    out["by_its_step"] = flow.coefficient_by_the_step(run["contestant"], zeta, 1.0 / gap.gas.time_of_the_stress)
    out["steps"] = f.steps
    out["looks"] = looks
    _counted(f, out)
    return out


MAKERS = {"timing": a_timing, "wave": a_wave, "wall": a_wall, "viscosity": a_viscosity}


def some_runs(make_backend, runs, say=print, done=None, made=()):
    """Makes the runs given, those of one size of gas on one backend, and
    gives each as it is made to `done`."""
    results = []
    backend = None
    for run in sorted(runs, key=lambda r: (r["particles"], r["id"])):
        for seed in range(1, run.get("seeds", 1) + 1):
            if (run["id"], seed) in made:
                continue
            if backend is None or backend.particles != run["particles"]:
                backend = None
                backend = make_backend(run["particles"])
            began = time.perf_counter()
            result = MAKERS[run["what"]](backend, run, seed)
            result["seconds_of_the_run"] = time.perf_counter() - began
            results.append(result)
            if run["what"] == "timing":
                found = "%.3e s a step (%.3e flight and sorting, %.3e collisions)%s" % (
                    result["seconds_per_step"], result["seconds_of_flight_and_sorting"],
                    result["seconds_of_the_collisions"], ", a part of a step" if "timed_on_a_part" in result else "",
                )
            elif run["what"] == "wall":
                found = "momentum %s of the closed form, %.1f s to the end" % (
                    ", ".join("%.5f" % look["momentum_over_the_closed_form"] for look in result["looks"]),
                    result["seconds_to_the_end"],
                )
            else:
                found = "viscosity %.5f, by its step %.5f%s" % (
                    result["viscosity"], result["by_its_step"],
                    ", %.1f s to the end" % result["seconds_to_the_end"] if "seconds_to_the_end" in result else "",
                )
            say(
                "%s seed %d  %-5s %-12s N %.1e, cells of %-7d zeta %.2f cost %-5d %-22s %s  (%.0f s)"
                % (
                    run["id"], seed, run["flow"], run["contestant"], run["particles"], run["per_cell"],
                    run["zeta"], run["cost"], result.get("way", ""), found, result["seconds_of_the_run"],
                )
            )
            if done:
                done(result)
    return results
