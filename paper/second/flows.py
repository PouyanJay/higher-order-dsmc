"""Three flows: figures-2/flows.pdf.

    uv run python second/flows.py

(a) A wall set suddenly in motion, the velocity of the gas at three times,
and (b) how far each method is off Bird's scheme at its shortest step in
it (Test 10); (c) argon and helium spun up in a cylinder, the two
densities at the end (Test 12), and (d) the same densities on a cut
across the cylinder; (e) vortices that grow between two cylinders (Test 11). Each
is at the longest step that all the four methods were given in it.
"""

import math

import numpy as np

from matplotlib.patches import Circle

from look import FULL, INK, NAVY, PERI, PLUM, SIZE, SOFT, arrow, bar, beside, levels, method, mixed, names, painted, plain, plt, power, put, save, title, words

import stored
from figure_flows import FOUR, STEP, TIMES, at

ARGON, HELIUM = "#d4358c", PERI[4]


def the_wall(one, two):
    name = "test-10-maxwell-molecules"
    lines = {l["name"]: l for l in stored.test(name)["lines"]}
    path = stored.test(name)["parameters"]["mean_free_path"]
    one.set_xlim(0, 32)
    one.set_ylim(0.0, 1.0)
    shades = [PERI[1], PERI[2], mixed(PERI[3], PERI[2], 0.35)]
    two.axhline(0.0, color=INK, linewidth=0.7, zorder=1.2)
    ends = {}
    for k, (when, _, time) in enumerate(reversed(TIMES)):
        line = lines["the closed form at " + when + " of the run" if when != "the end" else "the closed form at the end of the run"]
        x, y = np.array(line["x"]) / path, np.array(line["y"])
        some = x <= 32
        one.fill_between(x[some], 0.0, y[some], color=shades[k], linewidth=0, zorder=1 + 0.1 * k)
        one.plot(x[some], y[some], color=NAVY, linewidth=0.9, zorder=2.05 + 0.1 * k)
        of = "the velocity of the gas, over that of the wall, at %s of the run, " % when
        best = at(name, of + "at a very short step", "bird-batches", 0.05)
        for j, what in enumerate(FOUR):
            px, py, e = at(name, of + "Strang", what, STEP)
            part, m = slice(j, None, 4), method(what)
            inside = [(v / path, w) for v, w in zip(px[part], py[part]) if v / path < 32 and w > 0.004]
            one.plot(*zip(*inside), zorder=4, **m.points(3.5))
            if when == "the end":
                off = [100.0 * (a - b) for a, b in zip(py, best[1])]
                error = [100.0 * math.hypot(a, b) for a, b in zip(e, best[2])]
                five = [slice(i, i + 5) for i in range(0, 30, 5)]
                xs = np.array([sum(px[s]) / 5.0 / path for s in five])
                ys = np.array([sum(off[s]) / 5.0 for s in five])
                es = np.array([math.hypot(*error[s]) / 5.0 for s in five])
                two.plot(xs, ys, color=m.colour, zorder=3)
                two.errorbar(xs + 0.28 * (j - 1.5), ys, yerr=es, elinewidth=0.8, zorder=5, **m.points(3.5))
                ends[what] = ys[-1]
    arrow(one, (2.6, 0.62), (9.8, 0.62), INK, 0.7, size=5.5)
    words(one, "after 25, 50, 100", (10.3, 0.62), INK, SIZE - 0.3, ha="left")
    words(one, "mean collision times", (10.3, 0.545), INK, SIZE - 0.3, ha="left")
    names(one, FOUR, (0.70, 0.93), gap=10.0)
    one.set_xlabel("distance from the wall, in mean free paths")
    plain(one, "x", [0, 10, 20, 30])
    plain(one, "y", [0, 0.5, 1.0], ["0", "0.5", "1"])
    title(one, "a", "velocity of the gas beside a sliding wall")
    two.set_xlim(0, 36)
    two.set_ylim(-1.75, 0.75)
    beside(two, "Nanbu", (15.6, -1.14), (7, -5), method("nanbu").word)
    beside(two, "Bird and H-DSMC 2, 3", (21, 0.5), (0, 6), ha="center")
    plain(two, "y", [-1.5, -1.0, -0.5, 0.0, 0.5], ["−1.5%", "−1%", "−0.5%", "0", "+0.5%"])
    plain(two, "x", [0, 10, 20, 30])
    two.set_xlabel("distance from the wall, in mean free paths")
    title(two, "b", "error of each scheme after 100 mean collision times")


def the_densities(axis):
    name = "test-12-fast"
    axis.set_yscale("log")
    axis.set_xlim(0, 20)
    axis.set_ylim(1e-3, 20.0)
    tint = {"argon": ARGON, "helium": HELIUM}
    for line in stored.test(name)["lines"]:
        gas = line["name"].split()[-1]
        axis.plot(line["x"], line["y"], color=tint[gas], linewidth=1.3, zorder=2)
    found = {}
    for gas in ("argon", "helium"):
        of = "the number density at the end of the run, over that filled, of %s, Strang" % gas
        for j, what in enumerate(FOUR):
            x, y, e = at(name, of, what, STEP)
            some = [k for k in range(j, len(x), 4) if y[k] > 1.1e-3]
            axis.errorbar([x[k] for k in some], [y[k] for k in some], yerr=[min(e[k], 0.8 * y[k]) for k in some], elinewidth=0.7, zorder=4, **method(what).points(3.5))
        x, y, _ = at(name, of, "hdsmc-3", STEP)
        found[gas] = np.array([0.0] + list(x) + [20.0]) / 20.0, np.array([y[0]] + list(y) + [y[-1] * (y[-1] / y[-2]) ** 0.5])
    beside(axis, "helium", (4.5, 0.62), (0, 9), mixed(HELIUM, INK, 0.25), ha="center")
    beside(axis, "argon", (14.0, 4.5e-2), (-8, 5), mixed(ARGON, INK, 0.25), ha="right")
    power(axis, "y", -3, 1)
    plain(axis, "x", [0, 5, 10, 15, 20])
    axis.set_xlabel("distance from the axis")
    title(axis, "c", "density over that filled, in a spun cylinder")
    return found


def the_cuts(figure, axes, found):
    """Cuts across the cylinder, with the density of the runs."""
    side = np.linspace(-1, 1, 1100)
    away = np.hypot(*np.meshgrid(side, side))
    for axis, gas, places in (
        (axes[0], "argon", {0.001: 35, 0.01: 35, 0.1: 35, 1: 35}), (axes[1], "helium", {0.6: 35, 1: 35, 1.4: 35}),
    ):
        r, density = found[gas]
        shown = np.exp(np.interp(np.clip(away, 0, 1), r, np.log(np.maximum(density, 1e-6))))
        image = painted(axis, side, side, np.log10(shown), PLUM, -3, 1)
        rim = Circle((0, 0), 1.0, facecolor="none", edgecolor=NAVY, linewidth=1.2, zorder=5)
        axis.add_patch(rim)
        image.set_clip_path(rim)
        for level, angle in places.items():
            at = float(np.interp(math.log(level), np.log(np.maximum(density, 1e-6)), r))
            levels(axis, side, side, np.where(away < 1.0, shown, np.nan), {level: (at * math.cos(math.radians(angle)), at * math.sin(math.radians(angle)))}, colour="#ffffff" if level >= 0.1 else NAVY, width=0.55)
        axis.axis("off")
        axis.set_aspect("equal")
        axis.set_xlim(-1.03, 1.03)
        axis.set_ylim(-1.03, 1.03)
        words(axis, gas, (0, -1.20), mixed({"argon": ARGON, "helium": HELIUM}[gas], INK, 0.25))


def along(axis, text, x, y, level, colour):
    """The name of a curve under it, turned as the curve is."""
    place, n = np.interp(level, np.maximum.accumulate(y), x), 1.1
    a, b = axis.transData.transform([(place - n, np.interp(place - n, x, y)), (place + n, np.interp(place + n, x, y))])
    turn = np.arctan2(b[1] - a[1], b[0] - a[0])
    beside(axis, text, (place, level), (6.5 * np.sin(turn), -6.5 * np.cos(turn)), colour, ha="center", rotation=np.degrees(turn), rotation_mode="anchor")


def the_vortices(axis):
    axis.set_xlim(0, 20.0)
    axis.set_ylim(0, 3.45)
    for line in stored.test("test-11")["lines"]:
        if line["quantity"] != "the strength of the vortices along the time" or "speed 1.9 " not in line["name"]:
            continue
        name = stored.NAMES.get(line["method"], line["method"])
        m = method(name)
        x, y = np.array(line["x"]) / 1000.0, 100.0 * np.array(line["y"])
        if line["collision_fraction"] == 0.1:
            axis.plot(x, y, color=mixed(INK, "#ffffff", 0.62), linewidth=2.6, zorder=1.5)
            along(axis, "Bird, a very short step", x, y, 1.25, SOFT)
            continue
        name = stored.NAMES.get(line["method"], line["method"])
        m = method(name)
        x, y = np.array(line["x"]) / 1000.0, 100.0 * np.array(line["y"])
        if line["collision_fraction"] == 0.1:
            axis.plot(x, y, color=mixed(INK, "#ffffff", 0.62), linewidth=2.6, zorder=1.5)
            k = int(np.argmax(y > 1.15))
            beside(axis, "Bird, a very short step", (x[k], y[k]), (7, -4), SOFT)
            continue
        axis.plot(x, y, color=m.colour, zorder=3, linewidth=1.5 if name == "hdsmc-3" else 1.15)
        along(axis, m.name, x, y, {"nanbu": 1.9, "bird-batches": 1.35, "hdsmc-3": 1.35, "hdsmc-2": 1.25}[name], m.word)
    beside(axis, "Nanbu's end 12% too strong", (19.8, 3.02), (0, 7), method("nanbu").word, ha="right")
    plain(axis, "x", [0, 5, 10, 15, 20])
    plain(axis, "y", [0, 1, 2, 3], ["0", "1%", "2%", "3%"])
    axis.set_xlabel("time, in thousands of mean collision times")
    title(axis, "e", "strength of the vortices between two cylinders: when they set in is chance, how strong they end is not")


def main():
    figure = plt.figure(figsize=(FULL, 0.985 * FULL))
    the_wall(put(figure, 0.040, 0.032, 0.415, 0.228), put(figure, 0.575, 0.032, 0.415, 0.228))
    found = the_densities(put(figure, 0.055, 0.362, 0.400, 0.228))
    one, two = put(figure, 0.535, 0.360, 0.205, 0.205), put(figure, 0.755, 0.360, 0.205, 0.205)
    the_cuts(figure, (one, two), found)
    title(one, "d", "the same densities on a cut across it", at=1.04, up=4.5)
    bar(figure, 0.668, 0.610, 0.160, 0.0105, PLUM, "0.001", "10")
    the_vortices(put(figure, 0.040, 0.692, 0.950, 0.228))
    save(figure, "flows")


if __name__ == "__main__":
    main()
