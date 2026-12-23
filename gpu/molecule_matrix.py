"""The matrix of runs of a gas of molecules that turn (kernels.h,
molecule_force.py, gases.py): nitrogen and carbon dioxide, each with the
force that quantum mechanics gives two of its molecules, every collision
followed along its path with the two rods turning as they pass.

Three stages, each made only if the one before it passed:

  what a collision is
  M1, one collision:  a million pairs that meet in the gas at rest, at 300
                      and 6000 kelvin and at two strides: what a path
                      keeps, how long it is, and what a step of it costs
                      on the card;
  M2, path lengths:   400 000 pairs at 300, 1000 and 6000 kelvin, for how
                      the lengths of the paths are spread;

  is the gas right
  M3, at rest:        ten million molecules at rest, at two temperatures:
                      the flight and the turning are to stay at one
                      temperature, and spread as a gas at rest has them;
  M4, cold turning:   the turning starts at nothing, at three
                      temperatures: how fast it catches up with the flight;
  M5, viscosity:      a million molecules in a shear wave, to its end at
                      300 and 1000 kelvin, for the viscosity against the
                      one that the paper of the force calculated;
  M6, shock wave:     nitrogen, a million molecules at Mach 2.0 and at
                      6.1, against the waves that were measured;

  is it faster
  M9, size:           cells of 500, nitrogen with a million molecules
                      and with ten million, carbon dioxide with ten;
  M10, cells:         ten million of nitrogen in cells of 50 and of
                      50 000;
  M11, each idea:     the step in parts and the slow pairs carried, each
                      alone, at ten million of nitrogen;
  M12, hot gas:       ten million of nitrogen at 6000 kelvin, where the
                      paths are shorter.

The contestants are Bird's scheme in batches and the orders 2 and 3 of
H-DSMC with the step 2.4 made in five parts and in six. Nanbu's scheme is
not run, and neither is Bird's scheme with one thread to a cell
(`NOT_RUN`): in the checks it is still the gas that every other way is
held against. Since M5 the order 3 alone is held against Bird's scheme.

The blocks of the third stage are of those two, once each (`ROUNDS`), by
the author's word: Bird's scheme at the steps 1.2, 2.4 and 4.8, of which
its fastest counts, and the order 3 with the slow pairs carried. In M11
the order 3 is made in its longest single step too, and both with their
rounds waiting. They were of 344 runs with the order 2, a hundred million
molecules, carbon dioxide in every block and three to five rounds. The
matrix is of 83 runs.

M7 (Mach 8 in nitrogen with five times the particles, for the pictures)
and M8 (the shock wave in carbon dioxide) were dropped by the author for
what they cost (`DROPPED`): M7's two runs alone would take a card 170 to
660 hours by the seconds of M1 and M4. They keep their numbers. M6 was of
20 million molecules at nine Mach numbers with three schemes and two
seeds, 54 runs of 9 to 99 hours of a card each, and was cut by the author
to four.

M5 was of two million molecules in a wave of 100 mean free paths, at four
temperatures and with the order 2 at one of them, 18 runs in all. By the
seconds of M4 one of those takes a card 3 to 20 hours. The author cut it
to 300 and 1000 kelvin with Bird's scheme and the order 3, and to a
million molecules in a wave half as long, which dies four times as fast.

The temperatures of M3 to M5 lie in the table of the viscosity of each
paper, which the unit of time is taken from. At 6000 kelvin the tables
have ended, and the unit of time is taken from their last two lines
carried on; M12 is a timing, and hangs on it by the length of its step
alone.

Still open, and marked where they are set: the Mach numbers of the waves
that were measured in nitrogen, and the temperatures that the rate of the
turning is known at.

    python3 molecule_matrix.py [seconds for a step of a path of nitrogen]

lists the blocks and what each is of, and with the seconds, which M1
measures, what each would cost.
"""

import math
import time

import flow
import flow_experiment
import gases
import molecule_force
from flow import PERIODIC
from flow_experiment import _counted, _started, _timed, longest_of

GASES = ("nitrogen", "carbon-dioxide")
WHOLE = 2.4
IN_PARTS = ("hdsmc-2-5", "hdsmc-3-6")
WAITED = ("slots", "packed", "cells", "tested")
NOT_RUN = "bird-cells"
DROPPED = ("M7", "M8")
# How many times a block of timings is made, each on other cards: once
# (the author's word; it was 5, 3, 5 and 3).
ROUNDS = {"M9": 1, "M10": 1, "M11": 1, "M12": 1}
# The temperatures ahead of a wave that was measured are near that of a
# room. Of these nine places only two are run (`MACHS_RUN`), and the
# others hold their numbers: they are waves in argon.
MACHS_OF_NITROGEN = (1.55, 2.0, 2.31, 3.38, 3.8, 5.0, 6.1, 8.0, 9.0)
MACHS_OF_CARBON_DIOXIDE = (2.0, 5.0)
# Of the waves in nitrogen, what is run (the author's word): two, one
# weak and one strong, of a million molecules, once each. Jin and others
# (2026, arXiv:2602.07409, section IV and figure 6) hold their nitrogen at
# 300 kelvin against profiles of Alsmeyer (1976) at Mach 1.53, 2.0, 6.1
# and 10, all four in Figure 9 of his paper.
MACHS_RUN = (2.0, 6.1)
SHOCK_RUN_WITH = ("bird-batches", "hdsmc-3-8")
# OPEN: to be the temperatures that the rate of the turning is known at.
COLD = {"nitrogen": (300.0, 1000.0, 3000.0), "carbon-dioxide": (300.0, 1000.0, 2000.0)}
VISCOSITY = {"nitrogen": (100.0, 300.0, 1000.0, 3000.0), "carbon-dioxide": (200.0, 300.0, 1000.0, 2000.0)}
# Of those, what is run (the author's word).
VISCOSITY_RUN = (300.0, 1000.0)
VISCOSITY_RUN_WITH = ("bird-batches", "hdsmc-3-6")
AT_REST = (300.0, 1000.0)
HOT = 6000.0
# How long a trial of the ways of a contestant may take: a step of a
# hundred million molecules takes longer than the minute of the gases
# before.
TRIAL = 1800.0


def gas_at_rest_in_cells(copies, per_cell, zeta, gas=None):
    """A gas at rest with no ends, 200 cells along it."""
    return flow.gas_at_rest(copies, 200, per_cell, zeta, (PERIODIC, 0.0, 1.0), (PERIODIC, 0.0, 1.0), gas=gas)


flow_experiment.EVERY_FLOW["rest"] = gas_at_rest_in_cells


def gas_of(run):
    more = {key: run[key] for key in ("kelvin", "stride", "reach") if key in run}
    return gases.GASES[run["gas"]](**more)


def matrix(fewer=1, particles_of_the_wave=1000000, gases_of_the_matrix=GASES, particles_of_a_shock=1000000):
    """Every run. `fewer` divides the particles, for a rehearsal. A gas
    whose constants are not in yet has no runs. The made-up rotor can be
    named in the place of the two gases, for a rehearsal of the machinery
    alone: it is given the blocks of carbon dioxide."""
    runs = []

    def add(block, what, which, name, copies, per_cell, zeta, gas, kelvin, **more):
        if copies >= fewer:
            copies //= fewer
        else:
            copies, per_cell = 1, max(50, per_cell * copies // fewer)
        run = {
            "block": block, "what": what, "flow": which, "contestant": name, "copies": copies,
            "per_cell": per_cell, "zeta": zeta, "cost": 1, "gas": gas, "kelvin": kelvin, "trial": TRIAL,
        }
        run.update(more)
        if name == "bird-cells" and per_cell > 500:
            return
        gap = flow_experiment.gap_of(run)
        run.update({"particles": gap.particles, "cells": gap.cells, "gas_of_the_flow": gap.gas.name, "time_step": gap.time_step})
        runs.append(run)

    def pairs(block, what, gas, kelvin, count, **more):
        """Pairs on their own, with no flow about them."""
        run = {
            "block": block, "what": what, "flow": "pairs", "contestant": "paths", "copies": 1, "per_cell": count,
            "zeta": 0.0, "cost": 1, "gas": gas, "kelvin": kelvin, "pairs": max(1000, count // fewer),
        }
        run.update(more)
        run.update({"particles": run["pairs"], "cells": 1, "gas_of_the_flow": gas_of(run).name})
        runs.append(run)

    def both(block, name, copies, cells, zeta, gas, kelvin):
        """A contestant with its rounds waiting, and with every way."""
        add(block, "timing", "shear", name, copies, cells, zeta, gas, kelvin, long_step=True, waited=True, ways=WAITED)
        add(block, "timing", "shear", name, copies, cells, zeta, gas, kelvin, long_step=True)

    def of_bird(block, copies, cells, gas, kelvin):
        add(block, "timing", "shear", "bird-cells", copies, cells, WHOLE, gas, kelvin, long_step=True)
        for zeta in (1.2, 2.4, 4.8):
            add(block, "timing", "shear", "bird-batches", copies, cells, zeta, gas, kelvin, long_step=True)

    def shock(block, mach, name, gas, size, seeds, **more):
        import shock_matrix

        zeta = 3.2
        run = {
            "block": block, "what": "shock", "flow": "shock", "contestant": shock_matrix.in_parts(name, zeta), "mach": mach,
            "zeta": zeta, "gas": gas, "kelvin": 300.0, "cost": 1, "seeds": seeds, "long_step": True, "trial": TRIAL,
            "travel": 70.0 if mach < 2.0 else 45.0, "width": 0.25, "per_cell": 500, "copies": 1,
        }
        run.update(more)
        of_a_copy = shock_matrix.gap_of(run).particles
        run["copies"] = max(1, int(round(size / fewer / of_a_copy)))
        if run["copies"] == 1:
            run["per_cell"] = max(20, int(round(run["per_cell"] * size / fewer / of_a_copy)))
        gap = shock_matrix.gap_of(run)
        run.update({"particles": gap.particles, "cells": gap.cells, "gas_of_the_flow": gap.gas.name, "time_step": gap.time_step})
        runs.append(run)

    for gas in gases_of_the_matrix:
        try:
            gases.GASES[gas]()
        except molecule_force.NotInYet:
            continue
        for kelvin in (300.0, HOT):
            for stride in (gases.STRIDE_OF_MOLECULES, 0.5 * gases.STRIDE_OF_MOLECULES):
                pairs("M1", "collision", gas, kelvin, 1000000, stride=stride)
        for kelvin in (300.0, 1000.0, HOT):
            pairs("M2", "lengths", gas, kelvin, 400000)

        # A million molecules (the author's word of 20 December 2026): at
        # ten million a run does not fit a job, and a million shows the
        # two temperatures to a scatter of 0.0013.
        for kelvin in AT_REST:
            for name in ("bird-cells", "bird-batches") + IN_PARTS:
                add("M3", "rest", "rest", name, 10, 500, WHOLE, gas, kelvin, time=20.0, every=2.0, long_step=True)
        for kelvin in COLD.get(gas.replace("-shape", ""), COLD["nitrogen"]):
            for name in ("bird-batches",) + IN_PARTS:
                add("M4", "cold", "rest", name, 10, 500, WHOLE, gas, kelvin, time=20.0, every=0.1, long_step=True)
        # Cells of 500, as in M3 and M4, 250 of them along the wave.
        copies = max(1, particles_of_the_wave // (250 * 500))
        for kelvin in VISCOSITY.get(gas.replace("-shape", ""), VISCOSITY["nitrogen"]):
            for name in ("bird-batches", "hdsmc-3-6") + (("hdsmc-2-5",) if kelvin == 300.0 else ()):
                add("M5", "wave", "shorter-wave", name, copies, 500, WHOLE, gas, kelvin, seeds=1, long_step=True)

        three = ("bird-batches", "hdsmc-2", "hdsmc-3")
        if gas.startswith("nitrogen"):
            for mach in MACHS_OF_NITROGEN:
                for name in three:
                    # A way of 30 mean free paths, not the 45 of argon: a
                    # step waits for the longest path in each batch, so
                    # its time goes as the steps and not as the pairs.
                    shock("M6", mach, name, gas, particles_of_a_shock, 1, travel=30.0)
            for name in ("bird-batches", "hdsmc-3"):
                shock("M7", 8.0, name, gas, 5 * particles_of_a_shock, 1, pictures=True)
        else:
            for mach in MACHS_OF_CARBON_DIOXIDE:
                for name in three:
                    shock("M8", mach, name, gas, particles_of_a_shock, 2)

        for copies in (10, 100, 1000):
            of_bird("M9", copies, 500, gas, 300.0)
            for name in IN_PARTS:
                add("M9", "timing", "shear", name, copies, 500, WHOLE, gas, 300.0, long_step=True)
        for copies, cells in ((1000, 50), (1, 50000)):
            of_bird("M10", copies, cells, gas, 300.0)
            for name in IN_PARTS:
                both("M10", name, copies, cells, WHOLE, gas, 300.0)
        # Each idea alone: the second order in as many parts as the third,
        # both orders at the longest step that each takes in one part, and
        # the step in parts with its rounds waiting.
        both("M11", "hdsmc-2-6", 100, 500, WHOLE, gas, 300.0)
        for name in ("hdsmc-2", "hdsmc-3"):
            both("M11", name, 100, 500, longest_of(name), gas, 300.0)
        for name in IN_PARTS:
            add("M11", "timing", "shear", name, 100, 500, WHOLE, gas, 300.0, long_step=True, waited=True, ways=WAITED)
        of_bird("M12", 100, 500, gas, HOT)
        for name in IN_PARTS:
            add("M12", "timing", "shear", name, 100, 500, WHOLE, gas, HOT, long_step=True)
    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    # Bird's scheme with one thread to a cell is not run (the author's
    # word of 20 December 2026): it did not end a run of a million
    # molecules of nitrogen in 45 minutes, and Bird's scheme in batches
    # leaves the same gas bit for bit, which the checks show on the card.
    # Its runs are numbered and then left out, so that the other runs
    # keep the numbers that their files were made with. The blocks M7 and
    # M8 and the runs of M5, M6 and M9 to M12 that the author dropped are
    # left out in the same way.
    return [run for run in runs if run["contestant"] != NOT_RUN and run["block"] not in DROPPED
            and not dropped_of_m5(run) and not dropped_of_m6(run) and not dropped_of_the_speeds(run)]


def dropped_of_m5(run):
    return run["block"] == "M5" and not (run["kelvin"] in VISCOSITY_RUN and run["contestant"] in VISCOSITY_RUN_WITH)


def dropped_of_m6(run):
    return run["block"] == "M6" and not (run["mach"] in MACHS_RUN and run["contestant"] in SHOCK_RUN_WITH)


def dropped_of_the_speeds(run):
    """M9 to M12 with Bird's scheme, at its three steps, and the order 3:
    nitrogen up to ten million molecules, and carbon dioxide at ten
    million in M9 alone. The rounds that wait are for M11, which takes
    them against those of M9 that do not."""
    if run["what"] != "timing":
        return False
    if not run["contestant"].startswith(("bird", "hdsmc-3")):
        return True
    if run.get("waited") and run["block"] != "M11":
        return True
    if run["particles"] > 20000000:
        return True
    return not run["gas"].startswith("nitrogen") and not (run["block"] == "M9" and run["particles"] > 5000000)


def made_of(run):
    """How many times a run of the matrix is made in all."""
    return run.get("seeds", 1) * ROUNDS.get(run["block"], 1)


# ---------------------------------------------------------------- stage 1


def _spread(values):
    """Of some numbers: the mean, the middle, what one in a hundred and
    one in ten thousand are over, and the largest."""
    import numpy as np

    ordered = np.sort(np.asarray(values))
    n = len(ordered)
    return {
        "mean": float(ordered.mean()), "middle": float(ordered[n // 2]),
        "one_in_a_hundred_over": float(ordered[min(n - 1, int(0.99 * n))]),
        "one_in_ten_thousand_over": float(ordered[min(n - 1, int(0.9999 * n))]), "largest": float(ordered[-1]),
    }


def a_collision(backend, run, seed=1):
    """Pairs that meet in the gas at rest, each followed to its end and
    then backwards: what a path keeps, how long it is, and the seconds of
    the card for a step of a path."""
    import numpy as np

    from molecule_checks import _moving, pairs_coming_in

    gas = gas_of(run)
    inertia = gas.molecule.inertia_over_the_reduced_mass
    backend.set_gas(gas.numbers())
    starts, energies = pairs_coming_in(gas, run["pairs"], 1000 + seed)
    # Once for nothing, so that the card has the kernel and its numbers.
    backend.paths_of_molecules(starts[:1000], energies[:1000])
    backend.wait()
    began = time.perf_counter()
    ends, steps = backend.paths_of_molecules(starts, energies)
    backend.wait()
    seconds = time.perf_counter() - began
    ends, steps = np.asarray(ends), np.asarray(steps)
    # A few paths with the card to themselves: how long one thread takes
    # for a step, which is what a round that waits for its slowest path
    # waits for.
    few = min(64, run["pairs"])
    began = time.perf_counter()
    _, alone = backend.paths_of_molecules(starts[:few], energies[:few])
    backend.wait()
    seconds_alone = time.perf_counter() - began
    longest_alone = int(np.abs(np.asarray(alone)).max())
    moving, turning = _moving(ends, inertia)
    size = np.linalg.norm(starts[:, :3], axis=1) * np.linalg.norm(starts[:, 3:6], axis=1) + inertia * (
        np.linalg.norm(starts[:, 12:15], axis=1) + np.linalg.norm(starts[:, 15:18], axis=1)
    )
    back = np.array(ends)
    back[:, 3:6] *= -1.0
    back[:, 12:18] *= -1.0
    home, again = backend.paths_of_molecules(back, energies)
    home = np.asarray(home)
    speed = np.linalg.norm(starts[:, 3:6], axis=1)
    turns = np.linalg.norm(starts[:, 12:15], axis=1) + np.linalg.norm(starts[:, 15:18], axis=1)
    most = int(64 * 2.0 * gas.reach / gas.stride)
    out = dict(run)
    out.update({
        "seed": seed, "stride": gas.stride, "reach": gas.reach, "fades_from": gas.fades_from, "sites": len(gas.molecule.sites),
        "straight": 2.0 * gas.reach / gas.stride, "steps": _spread(np.abs(steps)),
        "cut_off": int(((steps <= 0) | (steps >= most)).sum()),
        "energy_off": _spread(np.abs(moving / energies - 1.0)),
        "turning_off": _spread(np.abs(turning - _moving(starts, inertia)[1]).max(1) / size),
        "backwards_off": _spread(np.maximum(
            np.abs(home[:, 3:6] + starts[:, 3:6]).max(1) / speed, np.abs(home[:, 12:18] + starts[:, 12:18]).max(1) / turns)),
        "seconds_of_the_paths": seconds, "steps_in_all": int(np.abs(steps).sum()),
        "seconds_for_a_step_of_a_path": seconds / float(np.abs(steps).sum()),
        "paths_alone": few, "seconds_alone": seconds_alone, "longest_alone": longest_alone,
        "seconds_for_a_step_of_one_thread": seconds_alone / longest_alone,
    })
    return out


def some_path_lengths(backend, run, seed=1):
    """How the lengths of the paths are spread: how many pairs take so
    many steps, in tens of steps, and the first few thousand as they were
    drawn."""
    import numpy as np

    from molecule_checks import pairs_coming_in

    gas = gas_of(run)
    backend.set_gas(gas.numbers())
    starts, energies = pairs_coming_in(gas, run["pairs"], 2000 + seed)
    backend.wait()
    began = time.perf_counter()
    _, steps = backend.paths_of_molecules(starts, energies)
    backend.wait()
    seconds = time.perf_counter() - began
    steps = np.abs(np.asarray(steps))
    tens, counts = np.unique(steps // 10, return_counts=True)
    out = dict(run)
    out.update({
        "seed": seed, "stride": gas.stride, "reach": gas.reach, "straight": 2.0 * gas.reach / gas.stride,
        "steps": _spread(steps), "counts_by_tens_of_steps": [[int(t), int(c)] for t, c in zip(tens, counts)],
        "as_drawn": [int(s) for s in steps[:6000]], "seconds_of_the_paths": seconds,
        "seconds_for_a_step_of_a_path": seconds / float(steps.sum()),
    })
    return out


# ---------------------------------------------------------------- stage 2


def _of_the_whole_gas(backend):
    """From every particle: how the flight and the turning are spread.
    For a gas at rest the mean fourth power of the speed is five thirds
    of the square of the mean square, and the mean square of the energy
    of the turning twice the square of its mean."""
    import numpy as np

    rows = np.asarray(backend.numbers_of_the_particles())
    speed = (rows[:, :3] ** 2).sum(1)
    turning = 0.5 * (rows[:, 3:] ** 2).sum(1)
    edges = np.linspace(0.0, 12.0, 49)
    return {
        "fourth_of_the_flight": float((speed * speed).mean() / speed.mean() ** 2),
        "second_of_the_turning": float((turning * turning).mean() / turning.mean() ** 2),
        "flight_by_axis": [float(x) for x in (rows[:, :3] ** 2).mean(0)],
        "turning_by_axis": [float(x) for x in (rows[:, 3:] ** 2).mean(0)],
        "turning_and_flight": float(np.corrcoef(speed, turning)[0, 1]),
        # In units of the temperature of the turning.
        "energies_of_the_turning": [int(c) for c in np.histogram(turning / turning.mean(), edges)[0]],
        "edges": [float(e) for e in edges],
    }


def _looked_at(backend, run, seed, cold):
    gap, f, out = _started(backend, run, seed, afresh=True)
    if cold:
        backend.warm_the_turning(0.0)
    steps = int(math.ceil(run["time"] / gap.time_step))
    every = max(1, int(round(run["every"] / gap.time_step)))
    start = flow.turning_of(backend.sums())
    looks = [(0.0, start["flight"], start["turning"])]
    seconds = 0.0
    for step in range(1, steps + 1):
        flown, collided = _timed(backend, f)
        seconds += flown + collided
        if step % every == 0 or step == steps:
            now = flow.turning_of(backend.sums())
            looks.append((step * gap.time_step, now["flight"], now["turning"]))
    end = flow.turning_of(backend.sums())
    out.update({
        "time_step": gap.time_step, "steps": steps, "looks_of": ["time", "flight", "turning"],
        "looks": [[round(v, 7) for v in look] for look in looks],
        "energy_moved_by": end["energy"] / start["energy"] - 1.0,
        "seconds_per_step": seconds / steps, "seconds_to_the_end": seconds,
        # Of one look, for a flight and a turning of independent molecules.
        "scatter": math.sqrt(5.0 / (3.0 * gap.particles)),
    })
    _counted(f, out)
    return gap, f, out, looks


def at_rest(backend, run, seed=1):
    """A gas at rest, left to its collisions: the temperature of its
    flight and of its turning at every look, and how both are spread in
    the end."""
    gap, f, out, looks = _looked_at(backend, run, seed, cold=False)
    later = [look for look in looks if look[0] >= 0.5 * run["time"]]
    out["flight"] = sum(look[1] for look in later) / len(later)
    out["turning"] = sum(look[2] for look in later) / len(later)
    out["flight_less_turning"] = out["flight"] - out["turning"]
    out.update(_of_the_whole_gas(backend))
    return out


def a_cold_turning(backend, run, seed=1):
    """The turning starts at nothing. The difference of the two
    temperatures dies, and the time that it dies in is fitted over the
    looks in which it falls from nine tenths to a tenth of what it was."""
    gap, f, out, looks = _looked_at(backend, run, seed, cold=True)
    first = looks[0][1] - looks[0][2]
    fitted = [(t, math.log((a - b) / first)) for t, a, b in looks if 0.1 * first < a - b < 0.9 * first]
    out["level"] = 0.6 * looks[0][1]
    out["flight"], out["turning"] = looks[-1][1], looks[-1][2]
    if len(fitted) >= 3:
        rate = -flow.slope([t for t, _ in fitted], [y for _, y in fitted])
        out["time_of_the_difference"] = 1.0 / rate
        # With the energy kept, the turning nears the flight of the moment
        # in five thirds of that time.
        out["time_of_the_turning"] = 5.0 / 3.0 / rate
        out["looks_fitted"] = len(fitted)
    return out


MAKERS = {"collision": a_collision, "lengths": some_path_lengths, "rest": at_rest, "cold": a_cold_turning}


def said_of(result):
    what = result["what"]
    if what in ("collision", "lengths"):
        line = "%.0f steps a path on average, %.0f at the most, %.2e s for a step of a path" % (
            result["steps"]["mean"], result["steps"]["largest"], result["seconds_for_a_step_of_a_path"])
        if what == "collision":
            line += "; energy off by %.1e on average and %.1e at the worst, %d cut off" % (
                result["energy_off"]["mean"], result["energy_off"]["largest"], result["cut_off"])
        return line
    if what == "rest":
        return "flight %.5f, turning %.5f (a scatter is %.5f), fourth of the flight %.4f (5/3), second of the turning %.4f (2), %.1f s to the end" % (
            result["flight"], result["turning"], result["scatter"], result["fourth_of_the_flight"],
            result["second_of_the_turning"], result["seconds_to_the_end"])
    return "flight %.5f and turning %.5f in the end, against %.5f; the turning nears the flight in %s; %.1f s to the end" % (
        result["flight"], result["turning"], result["level"],
        "%.3f" % result["time_of_the_turning"] if "time_of_the_turning" in result else "no time that could be fitted",
        result["seconds_to_the_end"])


# ------------------------------------------------------- what it would cost


SITES = {"nitrogen": 5, "carbon-dioxide": 7}


def work_of(run, steps_of_a_path=None):
    """A rough count of the steps of paths that a run takes, times the
    pairs of sites of its molecule: what the card's time goes as. The
    steps of a path are taken as 1.1 times those of a straight one until
    M2 has measured them."""
    gas = gas_of(run)
    # The made-up rotor that stands in for a gas in the list of the shape
    # has five sites; the papers give nitrogen five and carbon dioxide
    # seven.
    sites = SITES.get(run["gas"].replace("-shape", ""), len(gas.molecule.sites)) ** 2
    of_a_path = steps_of_a_path or 1.1 * 2.0 * gas.reach / gas.stride
    if run["flow"] == "pairs":
        # A path and the same backwards for M1.
        return (2.0 if run["what"] == "collision" else 1.0) * run["pairs"] * of_a_path * sites
    if run["what"] == "shock":
        import shock_matrix

        gap = shock_matrix.gap_of(run)
        steps = gap.time / gap.time_step
        # The gas behind the wave is denser and hotter, and by the end
        # about a third of the molecules are in it.
        busier = 1.0 + 0.3 * (gap.wave.density * math.sqrt(gap.wave.temperature) - 1.0)
    else:
        gap = flow_experiment.gap_of(run)
        busier = 1.0
        if run["what"] == "timing":
            # The trial of the ways, the steps before and those timed.
            steps = 60.0
        elif run["what"] == "wave":
            steps = flow.Wave(gap, 0.6).steps
        else:
            steps = run["time"] / gap.time_step
    paths = 0.5 * gap.particles * gas.meetings * gap.time_step * busier
    return steps * paths * of_a_path * sites


if __name__ == "__main__":
    import collections
    import sys

    rate = float(sys.argv[1]) if len(sys.argv) > 1 else None
    names = GASES
    every = matrix()
    if not every:
        # The shape of the matrix, with the made-up rotor in the place of
        # both gases: its runs are not runs of the paper.
        import shock_matrix

        print("the constants of nitrogen and of carbon dioxide are not in yet (molecule_force.py):")
        print("the matrix is listed with the made-up rotor in the place of each, for its shape alone")
        names = tuple(name + "-shape" for name in GASES)
        for name in names:
            gases.GASES[name] = shock_matrix.GASES[name] = gases.made_up_rotors
        every = matrix(gases_of_the_matrix=names)
    count = collections.Counter()
    work = collections.Counter()
    for run in every:
        count[(run["block"], run["gas"])] += made_of(run)
        work[run["block"]] += made_of(run) * work_of(run)
    for block in sorted({b for b, _ in count}, key=lambda b: int(b[1:])):
        line = "%-4s %s" % (block, "  ".join("%s %3d" % (name.split("-shape")[0], count[(block, name)]) for name in names))
        line += "   about %.1e steps of paths times pairs of sites" % work[block]
        if rate:
            # `rate` is the seconds for a step of a path of nitrogen, of
            # 25 pairs of sites, on a card of 0.001192 dollars a second.
            line += ", about %.0f dollars" % (work[block] * rate / 25.0 * 0.001192)
        print(line)
    print("%d runs: %s" % (sum(count.values()), ", ".join("%s %d" % (name.split("-shape")[0], sum(c for (b, g), c in count.items() if g == name)) for name in names)))
    if rate:
        print("about %.0f dollars in all, by a rough count of the paths" % (sum(work.values()) * rate / 25.0 * 0.001192))
