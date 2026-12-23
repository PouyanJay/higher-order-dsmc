"""The second matrix of runs on a flow: the gases and the flows of the
solver that the first matrix (flow_experiment.py) left out.

The first matrix was of Maxwell molecules between two planes, in three
flows. Here every other flow of the solver's tests is run, and the other
gases. Each block has timings of a whole step at a billion particles, as
the first matrix has, and runs taken to their end, for what the solver
measures in its own test of the flow:

  G, the gases:    the sheared gas of hard spheres, of variable hard
                   spheres and of variable soft spheres; and the shear
                   wave in them, for their viscosity (Test 5);
  H, heat:         the gas between a hot wall and a cold one, for its
                   heat conduction (Test 6);
  B, the beam:     a beam through a slab of gas, for what is left of it
                   at each depth (Test 8);
  D, the drift:    argon adrift in helium, with no flight, for the rate
                   at which the drift dies (Test 7);
  M, mixing:       argon and helium left to mix, for their coefficient
                   of diffusion (Test 13);
  T, the torque:   the gas between a turning cylinder and one at rest,
                   for the torque (Test 9);
  R, the vortices: the same between two mirrors, at speeds at which rings
                   of vortices set in, for their strength, their growth
                   and the critical speed (Test 11);
  S, spun up:      argon and helium in a cylinder whose wall turns, for
                   the times of spin-up and of separation (Test 12);
  V, a picture:    the vortices of block R in one copy of the flow, for
                   the field of the rings at two speeds.

A run to its end is of a billion particles where that costs little, and
of a hundred million or fewer where it would cost dollars; each says which.
After it, ten steps are timed as those of a timing run are, and the time
to the end is the time of a step times the steps.

The rule of the first matrix holds: a contestant is run at a step only if
the longest step of its cells is 1.2 times that step or more.
"""

import math

import cylinders
import flow
import gas_checks
import mixtures
from flow_experiment import SIX, _counted, _started, _timed, a_timing, a_viscosity, a_wall, a_wave, gap_of, takes

FOUR = ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3")
FIVE = SIX[1:]
SPEEDS_OF_THE_TORQUE = (0.4403, 0.8805, 1.2107, 1.5409)
SPEEDS_OF_THE_VORTICES = (1.5, 1.9, 2.1, 2.3)


def matrix(fewer=1):
    """Every run of the second matrix. `fewer` divides the particles, for
    a rehearsal on a small card."""
    runs = []

    def add(block, what, which, name, copies, per_cell, zeta, **more):
        if copies >= fewer:
            copies //= fewer
        else:
            copies, per_cell = 1, max(50, per_cell * copies // fewer)
        run = {
            "block": block, "what": what, "flow": which, "contestant": name, "copies": copies,
            "per_cell": per_cell, "zeta": zeta, "cost": 1,
        }
        run.update(more)
        gap = gap_of(run)
        run["particles"] = gap.particles
        run["cells"] = gap.cells
        run["gas_of_the_flow"] = gap.gas.name
        runs.append(run)

    # G: 200 cells across the gap, as in the first matrix.
    for gas in ("hard", "vhs", "vss"):
        for per_cell in (500, 50000) + ((5000000,) if gas == "hard" else ()):
            for name in SIX:
                add("G", "timing", "shear", name, 5 * 10**6 // per_cell, per_cell, 0.3, gas=gas)
    # The wave of a hundred million particles, in one copy of 500 cells.
    for gas, seeds in (("hard", 4), ("vhs", 2), ("vss", 2), ("soft-maxwell", 2)):
        for name in FIVE:
            add("G", "wave", "wave", name, 1, 200000, 0.3, gas=gas, seeds=seeds)
    for name in FIVE:
        if takes(name, 0.5):
            add("G", "wave", "wave", name, 1, 200000, 0.5, gas="hard", seeds=2)

    # H.
    for name in SIX:
        add("H", "timing", "heat", name, 10000, 500, 0.3)
    for name in FOUR:
        add("H", "heat", "heat", name, 10000, 500, 0.3, settle=300.0, time=300.0)
        add("H", "heat", "heat", name, 1000, 500, 0.3, gas="hard", settle=600.0, time=600.0)

    # B: 8 cells across the slab.
    for name in SIX:
        add("B", "timing", "beam", name, 50000, 2500, 0.3)
    for zeta in (0.1, 0.3, 0.5):
        for name in FOUR:
            if takes(name, zeta):
                add("B", "beam", "beam", name, 50000, 2500, zeta)

    # D: no flight, and every cell holds what the others do, so a
    # contestant takes any step that its order does: the collision
    # fraction of a cell is 1.163 times the step that is named.
    for per_cell in (1000, 100000):
        for name in SIX:
            add("D", "timing", "adrift", name, 5 * 10**7 // per_cell, per_cell, 0.3)
    for zeta in (0.1, 0.3, 0.4):
        for name in FOUR:
            add("D", "drift", "adrift", name, 50000, 1000, zeta)

    # M: 200 cells of 800 particles, as the solver has them.
    for name in SIX:
        add("M", "timing", "mix", name, 6250, 800, 0.3)
    for zeta in (0.3, 0.5):
        for name in FOUR:
            if takes(name, zeta):
                add("M", "mixing", "mix", name, 625, 800, zeta, time=4800.0)

    # T: 200 shells across the gap.
    for per_cell in (500, 5000000):
        for name in SIX:
            add("T", "timing", "torque", name, 5 * 10**6 // per_cell, per_cell, 0.3, speed=1.5409)
    for name in FOUR:
        add("T", "torque", "torque", name, 10000, 500, 0.3, speed=1.5409, settle=400.0, time=100.0)
    for speed in SPEEDS_OF_THE_TORQUE:
        for name in FOUR:
            add("T", "torque", "torque", name, 1000, 500, 0.3, speed=speed, settle=400.0, time=400.0)

    # R: 120 shells by 120 layers. A billion particles are 1653 copies of
    # the solver's gas of 42 particles to a cell, or one copy of 69 444.
    for copies, per_cell in ((1653, 42), (1, 69444)):
        for name in SIX:
            add("R", "timing", "vortices", name, copies, per_cell, 0.3, speed=1.9, card="B200")
    for speed in SPEEDS_OF_THE_VORTICES:
        for name in ("bird-cells", "nanbu", "hdsmc-2", "hdsmc-3"):
            add("R", "vortices", "vortices", name, 20, 42, 0.3, speed=speed, time=20000.0)

    # S: 100 shells of 2000 particles, as the solver has them.
    for name in SIX:
        add("S", "timing", "spin", name, 5000, 2000, 0.3)
    for name in ("bird-batches", "hdsmc-3"):
        add("S", "spin", "spin", name, 5000, 2000, 0.3)
    for name in FOUR:
        add("S", "spin", "spin", name, 500, 2000, 0.3)

    # V: one copy with the particles of twenty, so that the field can be
    # drawn. First rings well above the critical speed; then a speed that
    # is under the critical speed of the gas and above that of the gas that
    # Nanbu's scheme makes of it at a step of a half, where its viscosity
    # is an eighth too low.
    for name in ("bird-batches", "hdsmc-3"):
        add("V", "picture", "vortices", name, 1, 840, 0.3, speed=2.3, time=14000.0, stretches=56)
    for name in ("bird-batches", "nanbu", "hdsmc-3-2"):
        add("V", "picture", "vortices", name, 1, 840, 0.5, speed=1.56, time=40000.0, stretches=80)

    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    return runs


# ------------------------------------------------------- a run to its end


def _heat(f, run):
    gap = f.gap
    found = gas_checks.heat_conduction(f, run["settle"], run["time"])
    return {
        "found": found,
        "by_its_step": flow.coefficient_by_the_step(run["contestant"], gap.time_step, 1.0 / gap.gas.time_of_the_heat_flux),
    }


def _beam(f, run):
    gap = f.gap
    left, density = gas_checks.beam_left(f)
    return {
        "left": left, "density": density,
        "by_the_law": flow.share_of_the_beam_by_the_law(density, gap),
        "by_its_steps": flow.share_of_the_beam_by_the_steps(run["contestant"], density, gap),
        "found": left[4], "sent": f.sent,
    }


def _drift(f, run):
    return {
        "found": gas_checks.drift_rate(f),
        "by_its_step": mixtures.rate_of_the_drift_by_the_step(run["contestant"], f.gap),
        "collision_fraction_of_a_cell": f.gap.fraction,
    }


def _mixing(f, run):
    found, modes = gas_checks.mixing_rate(f, run["time"])
    return {
        "found": found, "modes": modes,
        "by_its_step": mixtures.diffusion_by_the_step(run["contestant"], f.gap, run["time"], 40),
    }


def _torque(f, run):
    found, _, looks = cylinders.torque_between(f, run["settle"], run["time"])
    return {"found": found, "looks": looks, "by_its_step": cylinders.torque_by_the_step(run["contestant"], f.gap)}


def _spin(f, run):
    found = cylinders.spun_up(f, run.get("time", 800.0))
    wall = found["rings"][-1]
    return {
        "found": found["spin_up"], "separation": found["separation"], "rings": found["rings"],
        "argon_at_the_wall": wall[1][0], "argon_by_the_law": wall[2][0],
        "helium_at_the_wall": wall[1][1], "helium_by_the_law": wall[2][1],
        "turned": found["turned"], "apart": found["apart"], "times": found["times"],
    }


def _vortices(f, run):
    """The rings of every copy stretch by stretch, and from them, copy by
    copy, what the solver takes from a run: the strongest ring in the
    end, its strength over the speed of the cylinder, the rate at which
    it grew, and the torque over that of the flow without rings."""
    gap = f.gap
    watch = cylinders.Vortices(f, run["time"])
    for _ in range(watch.stretches):
        watch.run_a_stretch()
    least = 5.0 * 2.0 / math.sqrt(gap.per_copy)
    copies = []
    for copy in range(gap.copies):
        of_the_copy = watch.of_a_copy(copy)
        strongest, strength = cylinders.in_the_end(of_the_copy)
        ring = of_the_copy[strongest]
        copies.append({
            "ring": strongest + 1, "strength": strength,
            "still_growing": cylinders.still_growing(ring, least),
            "growth": cylinders.rate_of_growth(ring, strength, watch.stretch) if strength > least else None,
            "course": [abs(a) for a in ring],
        })
    end = max(1, watch.stretches // 4)
    strengths = [c["strength"] for c in copies]
    mean = sum(strengths) / len(strengths)
    spread = math.sqrt(sum((s - mean) ** 2 for s in strengths) / max(1, len(strengths) - 1))
    grown = [c["growth"] for c in copies if c["growth"] is not None]
    return {
        "found": mean / gap.speed, "error": spread / math.sqrt(len(strengths)) / gap.speed,
        "strength": mean, "least": least,
        "torque": sum(watch.torques[-end:]) / end, "torques": watch.torques,
        "growth": sum(grown) / len(grown) if grown else None, "copies_that_grew": len(grown),
        "still_growing": sum(1 for c in copies if c["still_growing"]),
        "rings": [c["ring"] for c in copies], "strengths": strengths,
        "courses": [c["course"] for c in copies[:4]],
        "without_rings": watch.without,
    }


def _picture(f, run):
    """The field of the rings: the strength of each ring stretch by stretch,
    and place by place the number density, the velocity and the temperature
    of the gas, over the last quarter of the run and over single stretches
    on the way there. It is looked at every fourth collision time."""
    gap, backend = f.gap, f.backend
    stretches = run["stretches"]
    steps = max(1, int(round(run["time"] / stretches / gap.time_step)))
    every = max(1, int(round(4.0 / gap.time_step)))
    end = stretches - stretches // 4
    shown = sorted({int(round(end * k / 6.0)) for k in range(1, 6)})
    course, fields, whole = [], [], None

    def drawn(rows):
        """Row by row of the sums: the number density over the mean, the
        velocity along the radius, round and along the axis, and the
        temperature."""
        mean = sum(row[0] for row in rows) / len(rows)
        out = []
        for n, r, t, z, along, across in (row[:6] for row in rows):
            if n <= 0:
                out.append((0.0, 0.0, 0.0, 0.0, 0.0))
                continue
            v = (r / n, t / n, z / n)
            out.append((n / mean,) + v + (((along + across) / n - sum(x * x for x in v)) / 3.0,))
        return [[round(value, 5) for value in column] for column in zip(*out)]

    for stretch in range(1, stretches + 1):
        backend.forget_the_cells()
        added = None
        for step in range(1, steps + 1):
            f.step()
            if step % every == 0:
                backend.look_at_the_cells()
                if stretch in shown or stretch > end:
                    added = flow.added(added, backend.sums())
        course.append(backend.rings(gap.along, gap.layers, cylinders.MODES)[0])
        if stretch in shown:
            fields.append({"until": stretch * steps * gap.time_step, "field": drawn(added)})
        if stretch > end:
            whole = flow.added(whole, added)
    last = course[end:]
    strongest = max(range(cylinders.MODES), key=lambda m: sum(abs(row[m]) for row in last))
    strength = sum(abs(row[strongest]) for row in last) / len(last)
    return {
        "found": strength / gap.speed, "by_its_step": 0.0, "ring": strongest + 1, "strength": strength,
        "least": 5.0 * 2.0 / math.sqrt(gap.per_copy), "course": course, "stretch": steps * gap.time_step,
        "shells": gap.layers, "along": gap.along, "inner": gap.start, "gap": gap.length, "height": gap.height,
        "columns": ["density", "velocity_r", "velocity_theta", "velocity_z", "temperature"],
        "on_the_way": fields, "in_the_end": drawn(whole),
    }


MEASURES = {
    "picture": _picture, "heat": _heat, "beam": _beam, "drift": _drift, "mixing": _mixing, "torque": _torque,
    "spin": _spin, "vortices": _vortices,
}


def to_its_end(backend, run, seed=1):
    """A run taken to its end for what its flow is measured by, and then
    ten steps timed."""
    gap, f, out = _started(backend, run, seed, afresh=True)
    out["time_step"] = gap.time_step
    out.update(MEASURES[run["what"]](f, run))
    out["steps"] = f.steps
    times = sorted(_timed(backend, f) for _ in range(10))
    wholes = sorted(a + b for a, b in times)
    out["seconds_per_step"] = wholes[5]
    out["seconds_of_flight_and_sorting"] = sorted(a for a, _ in times)[5]
    out["seconds_of_the_collisions"] = sorted(b for _, b in times)[5]
    out["seconds_to_the_end"] = out["seconds_per_step"] * out["steps"]
    _counted(f, out)
    return out


MAKERS = {"timing": a_timing, "wave": a_wave, "wall": a_wall, "viscosity": a_viscosity}
MAKERS.update({what: to_its_end for what in MEASURES})


def said_of(result):
    """One line of what a run found."""
    what = result["what"]
    if what == "shock":
        import shock_matrix

        return shock_matrix.said_of(result)
    if what == "stream":
        import stream_matrix

        return stream_matrix.said_of(result)
    if what in ("collision", "lengths", "rest", "cold"):
        import molecule_matrix

        return molecule_matrix.said_of(result)
    if what == "timing":
        return "%.3e s a step (%.3e flight and sorting, %.3e collisions)%s" % (
            result["seconds_per_step"], result["seconds_of_flight_and_sorting"],
            result["seconds_of_the_collisions"], ", a part of a step" if "timed_on_a_part" in result else "",
        )
    if what == "wave":
        return "viscosity %.5f, by its step %.5f, %.1f s to the end" % (
            result["viscosity"], result["by_its_step"], result["seconds_to_the_end"])
    if what == "beam":
        return "left %.5f, by its steps %.5f, by the law %.5f, %.1f s to the end" % (
            result["found"], result["by_its_steps"][4], result["by_the_law"][4], result["seconds_to_the_end"])
    if what == "spin":
        return "spin-up %.3f, separation %.2f, argon at the wall %.4f (%.4f), %.1f s to the end" % (
            result["found"], result["separation"], result["argon_at_the_wall"], result["argon_by_the_law"],
            result["seconds_to_the_end"])
    if what == "vortices":
        return "strength %.5f +- %.5f of the speed, torque %.4f, growth %s in %d copies, %d still growing, %.1f s to the end" % (
            result["found"], result["error"], result["torque"],
            "%.2e" % result["growth"] if result["growth"] else "none", result["copies_that_grew"],
            result["still_growing"], result["seconds_to_the_end"])
    return "%s %.5f, by its step %.5f, %.1f s to the end" % (
        what, result["found"], result["by_its_step"], result["seconds_to_the_end"])


def some_runs(make_backend, runs, say=print, done=None, made=()):
    """Makes the runs given, those of one size of gas on one backend, and
    gives each as it is made to `done`."""
    import time

    results = []
    backend = None
    for run in sorted(runs, key=lambda r: (r["particles"], r["id"])):
        for seed in range(run.get("from_seed", 1), run.get("from_seed", 1) + run.get("seeds", 1)):
            if (run["id"], seed) in made:
                continue
            if backend is None or backend.particles != run["particles"]:
                backend = None
                backend = make_backend(run["particles"])
            began = time.perf_counter()
            try:
                if run["what"] == "shock":
                    import shock_matrix

                    result = shock_matrix.a_shock(backend, run, seed)
                elif run["what"] == "stream":
                    import stream_matrix

                    result = stream_matrix.a_stream(backend, run, seed)
                elif run["what"] in ("collision", "lengths", "rest", "cold"):
                    import molecule_matrix

                    result = molecule_matrix.MAKERS[run["what"]](backend, run, seed)
                else:
                    result = MAKERS[run["what"]](backend, run, seed)
            except Exception as error:  # noqa: BLE001
                result = dict(run)
                result.update({"seed": seed, "stopped": "%s: %s" % (type(error).__name__, error)})
            result["seconds_of_the_run"] = time.perf_counter() - began
            results.append(result)
            say(
                "%s seed %d  %-8s %-12s %-22s N %.1e, cells of %-7d zeta %.2f %-22s %s  (%.0f s)"
                % (
                    run["id"], seed, run["flow"], run["contestant"], run["gas_of_the_flow"],
                    run["particles"], run["per_cell"], run["zeta"], result.get("way", ""),
                    result.get("stopped") or said_of(result), result["seconds_of_the_run"],
                )
            )
            if done:
                done(result)
    return results


if __name__ == "__main__":
    import collections

    every = matrix()
    by_block = collections.Counter((run["block"], run["what"]) for run in every)
    for (block, what), count in sorted(by_block.items()):
        sizes = sorted({run["particles"] for run in every if run["block"] == block and run["what"] == what})
        print("%s %-9s %3d runs, of %s particles" % (block, what, count, ", ".join("%.1e" % s for s in sizes)))
    print(len(every), "runs")
