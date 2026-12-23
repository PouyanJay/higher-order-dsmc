"""The matrix of runs of a shock wave (shock.py), for the comparison with
the waves that were measured in argon.

  W1, the step:    variable hard spheres with the exponent of argon, at
                   Mach 8 and Mach 3.38, at steps from 0.1 to 1.6 collisions
                   counted behind the wave, each method with its step in
                   as few parts as its longest step leaves it;
  W2, the gases:   the thickness against the Mach number in variable hard
                   spheres of two exponents, at one step, for Bird's
                   scheme, Nanbu's and the orders 2 and 3;
  W3, argon:       the same with the collisions followed along their path
                   under the force of Lennard-Jones, at 300 kelvin ahead
                   of the wave;
  W4, at leisure:  Mach 8 with five times the particles, for the pictures:
                   the velocities by place, and the wave leaving the
                   mirror;
  W5, stages:      the orders 2 and 3 of H-DSMC beside the same orders
                   made of Nanbu's steps (layout.py, `Stages`), in the
                   fewest parts of each and in as many parts as H-DSMC
                   takes, in the gas of W1 and in argon;
  W6, own force:   W3 and the pictures of W4 again with the force that
                   quantum mechanics gives two atoms of argon
                   (argon_force.py) in the place of that of Lennard-Jones,
                   at the Mach numbers of W3 and at those of the waves
                   that Dias and Sharipov (2017) have computed with it.

`zeta` is the collision fraction of a whole step behind the wave, where it
is largest, by the bound of the rates and not by the collisions that are
made. The fewest parts leave each part the room of 1.2 times, as in the
matrices before.
"""

import math
import time

import flow
import gases
import shock
from flow_experiment import _counted, _name_of, fastest_way

# Those of the profiles that Alsmeyer measured (1976), with 8, of which
# Steinhilper's thesis (1972) prints one, and 5 between them.
MACHS = (1.55, 2.05, 2.31, 3.38, 3.8, 5.0, 6.5, 8.0, 9.0)
GASES = {
    "vhs-argon": lambda: gases.variable_hard_spheres(gases.EXPONENT_OF_ARGON),
    "vhs-0.72": lambda: gases.variable_hard_spheres(0.72),
    "followed": gases.atoms_followed,
    "argon": gases.argon,
    # Molecules that turn (molecule_matrix.py), at the temperature ahead
    # of the wave.
    "nitrogen": gases.nitrogen,
    "carbon-dioxide": gases.carbon_dioxide,
    "made-up-rotors": gases.made_up_rotors,
}
_made = {}


def gas_called(name, kelvin=None):
    if (name, kelvin) not in _made:
        _made[(name, kelvin)] = GASES[name]() if kelvin is None else GASES[name](kelvin=kelvin)
    return _made[(name, kelvin)]


def in_parts(name, zeta):
    """The contestant with the fewest parts that a step of `zeta` leaves
    it, each with the room of 1.2 times to the longest of its order."""
    if name.startswith("bird"):
        return name
    which, _ = flow.what_it_is(name)
    parts = int(math.ceil(1.2 * zeta / flow.longest_part(which) - 1e-9))
    return name if parts <= 1 else "%s-%d" % (name, parts)


def gap_of(run):
    gas = gas_called(run["gas"], run.get("kelvin"))
    return shock.stream_onto_a_mirror(
        run["mach"], run["copies"], run["per_cell"], run["zeta"], gas, travel=run["travel"],
        width=run["width"], fastest=6.0 if hasattr(gas, "well") else gases.FASTEST,
    )


def matrix(fewer=1, particles=20000000):
    runs = []

    def add(block, mach, name, zeta, gas, size=particles, seeds=1, **more):
        run = {
            "block": block, "what": "shock", "flow": "shock", "contestant": in_parts(name, zeta), "mach": mach,
            "zeta": zeta, "gas": gas, "cost": 1, "seeds": seeds, "long_step": True,
            # A weak wave takes longer to settle, and is wider.
            "travel": 70.0 if mach < 2.0 else 45.0, "width": 0.25, "per_cell": 500, "copies": 1,
        }
        run.update(more)
        of_a_copy = gap_of(run).particles
        run["copies"] = max(1, int(round(size / fewer / of_a_copy)))
        if run["copies"] == 1:
            run["per_cell"] = max(20, int(round(run["per_cell"] * size / fewer / of_a_copy)))
        gap = gap_of(run)
        run.update({
            "particles": gap.particles, "cells": gap.cells, "gas_of_the_flow": gap.gas.name, "time_step": gap.time_step,
        })
        runs.append(run)

    four = ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3")
    for mach in (8.0, 3.38):
        for zeta in (0.1, 0.4, 0.8, 1.6):
            for name in four:
                if zeta == 0.1 and name != "bird-batches":
                    continue
                add("W1", mach, name, zeta, "vhs-argon", seeds=3)
    for gas in ("vhs-argon", "vhs-0.72"):
        for mach in MACHS:
            for name in four:
                if gas == "vhs-argon" and mach in (8.0, 3.38):
                    continue  # W1 has them
                add("W2", mach, name, 0.8, gas, seeds=2)
    for mach in MACHS:
        for name in four:
            add("W3", mach, name, 3.2, "followed", seeds=2)
    for gas, zeta in (("vhs-argon", 0.8), ("followed", 3.2)):
        for name in ("bird-batches", "nanbu", "hdsmc-3"):
            add("W4", 8.0, name, zeta, gas, size=5 * particles, pictures=True)
    for gas, mach, zeta, seeds in (
        ("vhs-argon", 8.0, 0.8, 3), ("vhs-argon", 8.0, 1.6, 3), ("vhs-argon", 3.38, 0.8, 3), ("vhs-argon", 3.38, 1.6, 3),
        ("followed", 8.0, 3.2, 2), ("followed", 3.8, 3.2, 1),
    ):
        names = [in_parts(name, zeta) for name in ("bird-batches", "nanbu", "hdsmc-2", "stages-2", "hdsmc-3", "stages-3")]
        names += [in_parts("hdsmc-%d" % order, zeta).replace("hdsmc", "stages") for order in (2, 3)]
        for name in names:
            add("W5", mach, name, zeta, gas, seeds=seeds, contestant=name)
    for mach in MACHS:
        for name in four:
            add("W6", mach, name, 3.2, "argon", seeds=2)
    for mach in (2.0, 3.0, 4.0, 6.0, 7.0, 10.0):
        add("W6", mach, "hdsmc-3", 3.2, "argon", seeds=2)
    for name in ("bird-batches", "nanbu", "hdsmc-3"):
        add("W6", 8.0, name, 3.2, "argon", size=5 * particles, pictures=True)
    for number, run in enumerate(runs):
        run["id"] = "%s-%03d" % (run["block"], number)
    return runs


class _Clock:
    """The seconds of the steps of a wave, with no look in them: a step
    that was looked at counts for what the step before it took."""

    def __init__(self, backend):
        self.backend = backend
        self.whole = self.last = 0.0
        self.steps = 0

    def __call__(self, begins, looked=False):
        self.backend.wait()
        now = time.perf_counter()
        if begins:
            self.began = now
            return
        if not looked:
            self.last = now - self.began
        self.whole += self.last
        self.steps += 1


def a_shock(backend, run, seed=1):
    gap = gap_of(run)
    f = flow.Flow(backend, gap, run["contestant"], cost=1, seed=seed)
    out = dict(run)
    out["seed"] = seed
    chosen = []
    clock = _Clock(backend)

    def again():
        way, _ = fastest_way(backend, f, run, seed)
        if way is not None:
            chosen.append(_name_of(way))

    def tell(step, steps):
        # So that a long wave shows on the way how long it will take.
        print("  %s: step %d of %d, %.0f s in steps" % (run.get("id", "a wave"), step, steps, clock.whole), flush=True)

    again()
    measured, course = shock.run_the_wave(f, clock=clock, again=again, again_at=(0.15, 0.5), tell=tell)
    profile = measured.profile()
    out.update(shock.shape_of_the_wave(profile, gap.wave))
    out["way"] = chosen[-1] if chosen else "one thread to a cell"
    out["ways_chosen"] = chosen
    out["steps"] = f.steps
    out["speed_of_the_wave"] = measured.speed()
    out["speed_by_the_laws"] = gap.wave.out
    out["mean_free_path"] = shock.mean_free_path(gap.gas)
    out["profile_of"] = list(shock.PROFILE) + (list(shock.PROFILE_OF_THE_TURNING) if getattr(gap.gas, "turns", False) else [])
    out["profile"] = [[round(v, 6) for v in row] for row in profile]
    out["seconds_per_step"] = clock.whole / max(clock.steps, 1)
    out["seconds_to_the_end"] = out["seconds_per_step"] * f.steps
    if run.get("pictures"):
        out["course"] = shock.drawn_small(course, gap)
        out["velocities"] = {
            "columns": measured.across, "bins": measured.bins, "half": 0.5 * measured.columns * gap.width / shock.mean_free_path(gap.gas),
            "lowest": measured.lowest, "step": measured.step, "side_step": measured.side_step,
            "along": measured.along, "sideways": measured.sideways,
        }
    _counted(f, out)
    return out


def said_of(result):
    return "Mach %.1f, path over thickness %.4f, asymmetry %.3f, speed %.4f of the laws', %.1f s to the end" % (
        result["mach"], result["path_over_thickness"], result["asymmetry"],
        result["speed_of_the_wave"] / result["speed_by_the_laws"], result["seconds_to_the_end"])


if __name__ == "__main__":
    import collections
    import sys

    every = matrix(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    by = collections.Counter()
    work = collections.Counter()
    for run in every:
        gap = gap_of(run)
        by[run["block"]] += run["seeds"]
        work[run["block"]] += run["seeds"] * gap.time / gap.time_step * run["particles"]
    for block in sorted(by):
        print("%s: %d runs, %.2e particles times steps" % (block, by[block], work[block]))
