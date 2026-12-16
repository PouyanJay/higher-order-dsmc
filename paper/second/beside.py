"""H-DSMC beside the same orders made of Nanbu's steps: figures-2/beside.pdf.

    uv run python second/beside.py

(a) The pairs of each round of both, at one step; (b) and (c) how far the
stress and the fourth moment of the speed are off after two mean collision
times, for steps of several lengths, with the curves that the theory
gives (moments.py); (d) the speed in one cell against the size of the
gas; (e) the thickness of shock waves and (f) the time they take. A
billion particles in (b) and (c), eight gases each; twenty million in (e)
and (f).
"""

import collections
import math

import numpy as np

from look import FULL, INK, PERI, SIZE, method, mixed, names, plain, plt, power, put, save, title, words

import moments
import shock_data
import stored
from figure_beside import FOUR, LONGEST, TIME, WAVES, runs_of

SAID = ("model gas, Mach 8", "model gas, Mach 3.38", "argon, Mach 8", "argon, Mach 3.8")
DASH = {True: (None, None), False: (3.2, 1.8)}


def rounds(axis):
    axis.grid(False, axis="y")
    rows = (("stages-3", 0.0), ("hdsmc-3", 1.0), ("stages-2", 2.3), ("hdsmc-2", 3.3))
    for name, y in rows:
        left = 0.0
        for k, kinds in enumerate(moments.kinds_of(name, 0.5)):
            wide = 100.0 * 2.0 * sum(p for _, _, p in kinds)
            axis.barh(y, wide - 0.35, left=left, height=0.70, color=PERI[(2, 4, 6)[k]], linewidth=0, zorder=3)
            if wide > 5:
                words(axis, "round %d" % (k + 1) if wide > 12 else "%d" % (k + 1), (left + 0.5 * wide, y), INK if k == 0 else "white", SIZE - 1.0, va="center_baseline")
            left += wide
    plain(axis, "y", [y for _, y in rows], [method(n).name.replace("Runge-Kutta", "RK") for n, _ in rows])
    for label, (name, _) in zip(axis.get_yticklabels(), rows):
        label.set_color(method(name).word)
    axis.set_xlim(0, 50.5)
    axis.set_ylim(-0.55, 3.85)
    plain(axis, "x", [0, 25, 50], ["0", "25%", "50%"])
    axis.set_xlabel("particles that collide, step of 0.5")
    title(axis, "a", "the same work, otherwise shared")


def errors(axis, which, letter, title_):
    every = collections.defaultdict(list)
    for run in runs_of("K"):
        every[run["contestant"], run["steps"]].append(run)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlim(0.076, 1.25)
    axis.set_ylim(1e-5, 1e-1)
    for name in FOUR:
        m = method(name)
        at = np.exp(np.linspace(math.log(0.076), math.log(LONGEST[name]), 60))
        start = every[name, 4 if name.endswith("3") else 6][0]["measured"][-1]["at_the_start"]
        fourth, square = start[2] - 5.0 / 3.0 * start[0] ** 2, 2.0 / 3.0 * start[1] ** 2
        drawn = []
        for z in at:
            # Between whole numbers of steps, what each step leaves is
            # taken to the power of how many there are.
            n = TIME / z
            below = int(math.floor(n))
            found = []
            for k in (below, below + 1):
                s, d = moments.left(name, TIME / k, k, fourth, square) if TIME / k <= LONGEST[name] + 1e-9 else (np.nan, np.nan)
                found.append(abs(s - math.exp(-0.5 * TIME)) if which == "stress" else abs(d - moments.exact(TIME, fourth, square)))
            if np.isnan(found[0]):
                found[0] = found[1]
            drawn.append(math.exp((1 - n + below) * math.log(found[0]) + (n - below) * math.log(found[1])))
        axis.plot(at, drawn, color=m.colour, linewidth=1.2, dashes=DASH[name.startswith("hdsmc")], zorder=3)
        for (n, count), some in every.items():
            if n != name:
                continue
            values = []
            for run in some:
                q = run["measured"][-1]
                e, a, m4 = q["at_the_start"]
                values.append(q["stress_left"] - q["boltzmann_leaves"][0] if which == "stress" else q["fourth_moment"] - 5.0 / 3.0 * e * e - moments.exact(TIME, m4 - 5.0 / 3.0 * e * e, 2.0 / 3.0 * a * a))
            mean, error = stored.mean_and_error(values)
            if abs(mean) > 2.0 * error:
                axis.errorbar([TIME / count], [abs(mean)], yerr=[[min(2 * error, 0.8 * abs(mean))], [2 * error]], elinewidth=0.8, zorder=6, **m.points(4.0))
    plain(axis, "x", [0.1, 0.25, 0.5, 1.0])
    power(axis, "y", -5, -1)
    axis.set_xlabel("length of a step, in collision times")
    title(axis, letter, title_)


def sizes(axis):
    of = collections.defaultdict(dict)
    for run in runs_of("L"):
        of[run["particles"], run["zeta"]][run["contestant"]] = run["seconds_per_step"]
    many = sorted({k[0] for k in of})
    axis.set_xscale("log")
    for name in FOUR:
        m = method(name)
        y = [np.mean([of[n, z]["bird-batches"] / of[n, z][name] for z in (0.3, 0.5)]) for n in many]
        axis.plot(many, y, color=m.colour, linewidth=1.2, dashes=DASH[name.startswith("hdsmc")], zorder=3)
        axis.plot(many, y, zorder=5, **m.points(4.0))
    axis.axhline(1.0, color=INK, linewidth=0.7, zorder=1.5)
    axis.set_ylim(0.8, 4.0)
    axis.set_xlim(many[0] / 1.5, many[-1] * 1.5)
    plain(axis, "y", [1, 2, 3, 4], ["as Bird", "2×", "3×", "4×"])
    plain(axis, "x", many, ["1M", "10M", "100M", "1B"])
    axis.set_xlabel("particles")
    title(axis, "d", "speed in one cell")


def waves(axis, what, every):
    axis.grid(False, axis="y")
    for row, (_, gas, mach, zeta) in enumerate(WAVES):
        bird = every[gas, "bird-batches", mach, zeta]
        if row:
            axis.axhline(0.5 - row, color="white", linewidth=2.4, zorder=0.4)
        for k, name in enumerate(FOUR):
            m, runs = method(name), every[gas, name, mach, zeta]
            parts = lambda r: int((r["contestant"].split("-") + ["1"])[2])
            runs = [r for r in runs if parts(r) == min(map(parts, runs))]
            at = 0.30 - 0.20 * k - row
            if what == "thickness":
                a, da = stored.mean_and_error([1.0 / r["path_over_thickness"] for r in runs])
                b, db = stored.mean_and_error([1.0 / r["path_over_thickness"] for r in bird])
                error = 200.0 * math.hypot(da, db) / b
                axis.errorbar([100.0 * (a / b - 1.0)], [at], xerr=[error if np.isfinite(error) else 0.0], elinewidth=0.8, zorder=5, **m.points(4.0))
            else:
                seconds = lambda some: np.median([r["seconds_to_the_end"] for r in some])
                value = seconds(bird) / seconds(runs)
                axis.plot([1.0, value], [at, at], color=mixed(m.colour, "#ffffff", 0.35), linewidth=1.3, zorder=3, solid_capstyle="butt")
                axis.plot([value], [at], zorder=5, **m.points(4.0))
    plain(axis, "y", [-k for k in range(4)], SAID if what == "thickness" else [""] * 4)
    axis.set_ylim(-len(WAVES) + 0.5, 0.5)


def main():
    figure = plt.figure(figsize=(FULL, 0.765 * FULL))
    rounds(put(figure, 0.085, 0.034, 0.225, 0.260))
    b = put(figure, 0.400, 0.034, 0.255, 0.260)
    errors(b, "stress", "b", "error of the stress")
    errors(put(figure, 0.735, 0.034, 0.255, 0.260), "fourth", "c", "error of the fourth moment")
    top, high = 0.420, 0.260
    d = put(figure, 0.085, top, 0.225, high)
    sizes(d)
    names(d, FOUR, (0.18, -0.262), across=103.0, size=SIZE)
    every = shock_data.waves("stages-H100-*.json")
    low = [put(figure, left, top, 0.225, high) for left in (0.505, 0.765)]
    waves(low[0], "thickness", every)
    low[0].axvline(0.0, color=INK, linewidth=0.7, zorder=2)
    plain(low[0], "x", [-1, 0, 1], ["−1%", "0", "+1%"])
    low[0].set_xlabel("off Bird's")
    title(low[0], "e", "thickness of a shock")
    waves(low[1], "speed", every)
    low[1].axvline(1.0, color=INK, linewidth=0.7, zorder=2)
    plain(low[1], "x", [1, 1.5, 2], ["as Bird", "1.5×", "2×"])
    low[1].set_xlabel("times as fast")
    title(low[1], "f", "its speed")
    save(figure, "beside")


if __name__ == "__main__":
    main()
