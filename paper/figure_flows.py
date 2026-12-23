"""Four flows: figures/flows.pdf.

    uv run python figure_flows.py

(a) A wall set suddenly in motion, the velocity of the gas at three times,
and (b) how far each method is off Bird's scheme at its shortest step in
it (Test 10); (c) argon and helium spun up in a cylinder, the two
densities at the end (Test 12); (d) vortices that grow between two
cylinders (Test 11). Each is at the longest step that all the four methods
were given in it. When the vortices of (d) set in is chance, since they
grow out of the scatter of the particles: how strong they end is not.
"""

import math

import numpy as np
from matplotlib.patches import Circle
from matplotlib.ticker import FixedLocator

import stored
import style
from style import FIELD, HAIR, HEAT, INK, QUIET, THIRD, TWO, badge, glow, headline, mixed, plt, save

FOUR = ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3")
TIMES = (("a quarter", 0.25, 25), ("a half", 0.5, 50), ("the end", 1.0, 100))
STEP = 0.3


def at(name, quantity, method, step):
    for curve in stored.curves(name, quantity):
        if curve["method"] == method and curve["collision_fraction"] == step:
            ps = [p for p in curve["points"] if p["measured"]]
            return [p["x"] for p in ps], [p["measured"]["mean"] for p in ps], [p["measured"]["error"] for p in ps]
    raise KeyError((name, quantity, method, step))


def the_wall(one, two):
    name = "test-10-maxwell-molecules"
    lines = {l["name"]: l for l in stored.test(name)["lines"]}
    path = stored.test(name)["parameters"]["mean_free_path"]
    one.set_xlim(0, 32)
    one.set_ylim(0.0, 1.0)
    for k, (when, _, time) in enumerate(reversed(TIMES)):
        line = lines["the closed form at " + when + " of the run" if when != "the end" else "the closed form at the end of the run"]
        shade = mixed(THIRD, "#ffffff", 0.62 - 0.20 * k)
        x, y = np.array(line["x"]) / path, np.array(line["y"])
        some = x <= 32
        one.fill_between(x[some], 0.0, y[some], color=shade, alpha=0.30, linewidth=0, zorder=1 + 0.1 * k)
        one.plot(x[some], y[some], color="white", linewidth=2.6, zorder=2 + 0.1 * k)
        one.plot(x[some], y[some], color=mixed(THIRD, INK, 0.15 + 0.25 * k), linewidth=1.3, zorder=2.05 + 0.1 * k)
        of = "the velocity of the gas, over that of the wall, at %s of the run, " % when
        if when == "the end":
            of = "the velocity of the gas, over that of the wall, at the end of the run, "
        best = at(name, of + "at a very short step", "bird-batches", 0.05)
        for j, method in enumerate(FOUR):
            px, py, e = at(name, of + "Strang", method, STEP)
            part = slice(j, None, 4)
            inside = [(v / path, w) for v, w in zip(px[part], py[part]) if v / path < 32 and w > 0.004]
            one.plot([p[0] for p in inside], [p[1] for p in inside], linestyle="none", zorder=4, **style.method(method).points(4.4))
            if when == "the end":
                off = [100.0 * (a - b) for a, b in zip(py, best[1])]
                error = [100.0 * math.hypot(a, b) for a, b in zip(e, best[2])]
                five = [slice(i, i + 5) for i in range(0, 30, 5)]
                xs = np.array([sum(px[s]) / 5.0 / path for s in five])
                ys = np.array([sum(off[s]) / 5.0 for s in five])
                es = np.array([math.hypot(*error[s]) / 5.0 for s in five])
                m = style.method(method)
                if m.badge == "1":
                    two.fill_between(xs, ys - es, ys + es, color=m.colour, alpha=0.16, linewidth=0, zorder=1)
                glow(two, xs, ys, m.colour, 1.5, strength=0.8 if m.badge in "13" else 0.0)
                two.errorbar(xs + 0.28 * (j - 1.5), ys, yerr=es, linestyle="none", elinewidth=0.9, zorder=5, **m.points(4.4))
                badge(two, xs[-1], ys[-1], m, across=(13, {"B": -6.5, "1": -1.5, "2": 3.0, "3": 7.5}[m.badge]), size=6.6)
        spot = {25: (9.95, 0.128), 50: (12.1, 0.196), 100: (14.6, 0.285)}[time]
        one.text(*spot, "$t=%d$" % time, fontsize=6.8, color=mixed(THIRD, INK, 0.15 + 0.25 * k), zorder=7, ha="center", va="center")
    one.set_xlabel("Distance from the wall, in mean free paths")
    one.set_ylabel("Velocity over that of the wall")
    headline(one, "a", "A wall set suddenly in motion", "The gas is dragged along: curves in closed form, points the particles")
    two.axhline(0.0, color=INK, linewidth=0.9, zorder=1.2)
    two.set_xlim(0, 39)
    two.set_ylim(-1.75, 0.85)
    two.yaxis.set_major_locator(FixedLocator([-1.5, -1.0, -0.5, 0.0, 0.5]))
    two.set_xlabel("Distance from the wall, in mean free paths")
    two.set_ylabel("Error (% of the velocity of the wall)")
    headline(two, "b", "Who is off, at $t=100$", "Against Bird's scheme at a very short step")


def disk(axis, radius, value, levels, colours, title):
    """A cylinder seen from its end: its gas by the distance from the axis."""
    n = 900
    side = np.linspace(-1.0, 1.0, n)
    away = np.hypot(*np.meshgrid(side, side))
    field = np.interp(away * radius[-1], radius, np.log10(np.maximum(value, 1e-6)))
    image = axis.imshow(field, extent=(-1, 1, -1, 1), cmap=colours, vmin=math.log10(levels[0]), vmax=math.log10(levels[-1]), origin="lower", interpolation="bicubic")
    image.set_clip_path(Circle((0, 0), 0.997, transform=axis.transData))
    axis.add_patch(Circle((0, 0), 1.0, facecolor="none", edgecolor=INK, linewidth=1.2))
    axis.annotate(title, (0.0, -1.0), xytext=(0, -5), textcoords="offset points", ha="center", va="top", fontfamily=style.BOLD, fontsize=7.6)
    axis.set_xlim(-1.02, 1.02)
    axis.set_ylim(-1.02, 1.02)
    axis.set_aspect("equal")
    axis.axis("off")
    return image


def the_cylinder(figure, axis, first, second, scale):
    name = "test-12-fast"
    test = stored.test(name)
    axis.set_yscale("log")
    axis.set_xlim(0, 21.4)
    axis.set_ylim(1e-3, 14.0)
    tint = {"argon": HEAT(0.62), "helium": FIELD(0.50)}
    for line in test["lines"]:
        gas = line["name"].split()[-1]
        axis.fill_between(line["x"], 1e-3, np.maximum(line["y"], 1e-3), color=tint[gas], alpha=0.13, linewidth=0, zorder=1)
        axis.plot(line["x"], line["y"], color=tint[gas], linewidth=1.5, zorder=2)
    for gas, axis_of_it, where in (("argon", first, (12.0, 2.2e-3)), ("helium", second, (4.6, 0.95))):
        of = "the number density at the end of the run, over that filled, of %s, Strang" % gas
        for j, method in enumerate(FOUR):
            x, y, e = at(name, of, method, STEP)
            some = [k for k in range(j, len(x), 4) if y[k] > 1.1e-3]
            axis.errorbar([x[k] for k in some], [y[k] for k in some], yerr=[min(e[k], 0.8 * y[k]) for k in some], linestyle="none", elinewidth=0.8, zorder=4, **style.method(method).points(4.4))
        axis.text(*where, gas, fontsize=8.0, fontfamily=style.BOLD, color=mixed(tint[gas], INK, 0.2))
        x, y, _ = at(name, of, "hdsmc-3", STEP)
        image = disk(axis_of_it, np.array([0.0] + list(x) + [20.0]), np.array([y[0]] + list(y) + [y[-1] * (y[-1] / y[-2]) ** 0.5]), (1e-3, 10.0), HEAT, gas)
    bar = figure.colorbar(image, cax=scale, orientation="horizontal")
    bar.set_ticks([-3, -2, -1, 0, 1])
    bar.set_ticklabels(["0.001", "0.01", "0.1", "1", "10"])
    bar.outline.set_visible(False)
    scale.tick_params(labelsize=6.6, length=0, pad=3)
    scale.set_xlabel("Number density over that filled", fontsize=7.0, labelpad=3)
    axis.set_xlabel("Distance from the axis")
    axis.set_ylabel("Number density over that filled")
    headline(axis, "c", "Argon and helium in a spun cylinder", "The heavy gas is thrown to the wall, the light one stays")
    headline(first, "d", "Seen from the end", "H-DSMC, third order")


def the_vortices(axis):
    axis.set_xlim(0, 21.2)
    axis.set_ylim(0, 3.35)
    for line in stored.test("test-11")["lines"]:
        if line["quantity"] != "the strength of the vortices along the time" or "speed 1.9 " not in line["name"]:
            continue
        m = style.method(stored.NAMES.get(line["method"], line["method"]))
        x, y = np.array(line["x"]) / 1000.0, 100.0 * np.array(line["y"])
        if line["collision_fraction"] == 0.1:
            axis.plot(x, y, color=HAIR, linewidth=4.5, zorder=1.5)
            axis.annotate("Bird, a very\nshort step", (9.9, 1.25), xytext=(8, -16), textcoords="offset points", fontsize=6.8, color=QUIET, linespacing=1.2)
            continue
        glow(axis, x, y, m.colour, 1.6, zorder=3, strength=0.7 if m.badge in "13" else 0.0)
        k = int(np.argmax(y > 1.3))
        badge(axis, x[k], y[k], m, size=6.8)
    axis.annotate("Nanbu's vortices end 12% too strong", (20.0, 3.0), xytext=(0, 5), textcoords="offset points", ha="right", fontsize=6.8, color=mixed(style.NANBU, INK, 0.35))
    axis.set_xlabel("Time, in thousands of mean collision times")
    axis.set_ylabel("Strength (% of the speed of the cylinder)")
    headline(axis, "e", "Vortices between two cylinders", "When they set in is chance; how strong they end is not")


def main():
    figure = plt.figure(figsize=(TWO, 1.14 * TWO))
    whole = figure.add_gridspec(3, 2, left=0.072, right=0.985, bottom=0.05, top=0.942, hspace=0.60, wspace=0.19)
    the_wall(figure.add_subplot(whole[0, 0]), figure.add_subplot(whole[0, 1]))
    right = whole[1, 1].subgridspec(2, 2, height_ratios=(1.0, 0.045), hspace=0.36, wspace=0.08)
    the_cylinder(figure, figure.add_subplot(whole[1, 0]), figure.add_subplot(right[0, 0]), figure.add_subplot(right[0, 1]), figure.add_subplot(right[1, :]))
    the_vortices(figure.add_subplot(whole[2, :]))
    save(figure, "flows")


if __name__ == "__main__":
    main()
