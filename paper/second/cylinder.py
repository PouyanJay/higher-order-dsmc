"""Argon at Mach 10 past a cylinder: figures-2/cylinder.pdf.

    uv run python second/cylinder.py

(a) The density above the axis and the temperature below it, with the
paths of the gas, by H-DSMC of the third order: the fields of the runs, and
on their lines the values, over those of the stream. (b) The density, the temperature and the speed on the way to
the front of the cylinder. (c) to (e) The pressure, the friction and the
heat that the wall is given, from the front to the rear, against the
calculation that Lofthouse (2008) published. (f) and (g) What the step of
Nanbu's scheme and that of H-DSMC change in the temperature, against
Bird's scheme, at a step four times as long. (h) The drag and the heat at
the front against the published ones.
"""

import math

import numpy as np

from matplotlib.patches import Circle

from look import EMBER, FULL, INK, NAVY, PERI, SECOND, SIGNED, SIZE, SOFT, THIRD, VIOLET, arrow, bar, flat, levels, method, mixed, painted, plain, plt, put, save, title, words

from figure_cylinder import DENSITIES, SHOWN, Field, load, published

LEFT, RIGHT, WIDE = -2.35, 4.35, 2.75
WARM = "#e8552f"


def body(axis, named=True):
    axis.add_patch(Circle((0, 0), 1.0, facecolor=PERI[1], edgecolor=NAVY, linewidth=0.9, zorder=6))
    if named:
        words(axis, "cylinder", (0, 0), INK)


def paths(field, starts, length=14.0, step=0.02):
    """The paths that the gas takes from these places on."""
    out = []
    for start in starts:
        at, line = np.array(start, float), [np.array(start, float)]
        for _ in range(int(length / step)):
            def way(p):
                u = field.at("speed_along", p[:1], p[1:], 1.0)[0], field.at("speed_across", p[:1], p[1:], 1.0)[0] * np.sign(p[1])
                u = np.nan_to_num(np.array(u))
                return u / max(np.hypot(*u), 1e-9)
            middle = at + 0.5 * step * way(at)
            at = at + step * way(middle)
            if at[0] > RIGHT or abs(at[1]) > WIDE or np.hypot(*at) < 1.004:
                break
            line.append(at.copy())
        out.append(np.array(line))
    return out


def grid(many, near=-WIDE):
    x = np.linspace(LEFT, RIGHT, many)
    y = np.linspace(near, WIDE, int(many * (WIDE - near) / (RIGHT - LEFT)))
    return np.meshgrid(x, y)


def of_the_map(axis, near):
    flat(axis, equal=True)
    axis.set_xlim(LEFT, RIGHT)
    axis.set_ylim(near, WIDE)
    plain(axis, "x", [-2, -1, 0, 1, 2, 3, 4])
    plain(axis, "y", [t for t in (-2, -1, 0, 1, 2) if t >= near])


def the_flow(figure, axis, run):
    field = Field(run)
    x, y = grid(1500)
    density, warm = field.at("density", x, y, 0.8), field.at("temperature", x, y, 0.8)
    h, v = x[0], y[:, 0]
    up, down = v >= 0, v <= 0
    painted(axis, h, v, np.where(y >= 0, np.log10(density), np.nan), VIOLET, -1.0, 1.6)
    painted(axis, h, v, np.where(y < 0, warm, np.nan), EMBER, 0.0, 36.0)
    levels(axis, h, v[up], density[up], {0.2: None, 0.4: (1.85, 0.30), 0.8: (2.75, 1.86), 1.2: (1.60, 1.95), 2: (0.74, 2.38), 4: None}, colour=NAVY)
    levels(axis, h, v[up], density[up], [8, 16], colour="#ffffff", width=0.45)
    levels(axis, h, v[down], warm[down], {2: (-2.12, -1.55), 8: (1.50, -1.16), 14: (0.98, -2.45)}, colour=NAVY)
    levels(axis, h, v[down], warm[down], {20: (-0.42, -1.70), 26: (-1.05, -1.12), 31: (-1.40, -0.42)}, colour="#ffffff")
    for sign in (-1, 1):
        for line in paths(field, [(LEFT + 0.02, sign * high) for high in (0.12, 0.45, 0.9, 1.45, 2.1)]):
            axis.plot(line[:, 0], line[:, 1], color=mixed(INK, "#ffffff", 0.12), linewidth=0.55, zorder=3)
            k = int(np.argmax(line[:, 0] > -2.02))
            arrow(axis, line[k - 4], line[k], mixed(INK, "#ffffff", 0.12), 0.5, size=4.2)
    axis.axhline(0.0, color=INK, linewidth=0.6, zorder=4)
    body(axis)
    of_the_map(axis, -WIDE)
    words(axis, "density", (LEFT + 0.12, WIDE - 0.24), NAVY, SIZE + 0.2, ha="left")
    words(axis, "temperature", (LEFT + 0.12, -WIDE + 0.24), mixed("#b02668", INK, 0.3), SIZE + 0.2, ha="left")
    axis.set_xlabel("along the stream, in radii")
    title(axis, "a", "argon at Mach 10 past a cylinder: H-DSMC 3")


def the_way_to_the_front(axis, runs):
    """Each over its largest: the temperature over that of the stream
    brought to rest, the speed over the stream's, the density over 60."""
    third, bird = Field(runs["hdsmc-3"]), Field(runs["bird-batches"])
    for name, top, word, colour, spot, ha in (
        ("temperature", 34.07, "temperature", WARM, (-1.71, 0.97), "right"), ("speed_along", 12.858, "speed", THIRD, (-2.02, 0.83), "right"), ("density", 60.0, "density", SECOND, (-1.36, 0.125), "right"),
    ):
        x, y = third.to_the_front(name)
        axis.plot(x, y / top, color=colour, linewidth=1.3)
        x, y = bird.to_the_front(name)
        at = np.linspace(-2.55, -1.003, 26)
        axis.plot(at, np.interp(at, x[::-1], (y / top)[::-1]), zorder=5, **method("bird-batches").points(2.5))
        words(axis, word, spot, mixed(colour, INK, 0.25), SIZE - 0.2, ha=ha)
    words(axis, "lines: H-DSMC 3\nsquares: Bird", (-2.52, 0.50), INK, SIZE - 0.6, ha="left", linespacing=1.25)
    axis.set_xlim(-2.6, -1.0)
    axis.set_ylim(0, 1.06)
    plain(axis, "x", [-2.5, -2.0, -1.5, -1.0], ["1.5", "1", "0.5", "wall"])
    plain(axis, "y", [0, 0.5, 1], ["0", "0.5", "1"])
    axis.set_xlabel("distance from the front, in radii")
    title(axis, "b", "on the way to the front")


# The pressure of the stream over half its density and the square of its
# speed. The thesis takes it off the pressure on the wall; it is put back.
OF_THE_STREAM = 2.0 * 1.380649e-23 * 200.0 / (6.63e-26 * 2624.0**2)


def along_the_wall(axis, every, quantity, letter, words_):
    column = {"C_P": 1, "C_F": 2, "C_H": 3}[quantity]
    for label, _ in DENSITIES:
        if (label, "hdsmc-3") not in every:
            continue
        for name in ("nanbu", "bird-batches", "hdsmc-3"):
            some = every.get((label, name))
            if some:
                wall = np.mean([np.array(r["wall"]) for r in some], axis=0)
                wide = max(1, len(wall) // 90)
                wall = wall[: len(wall) // wide * wide].reshape(-1, wide, 4).mean(axis=1)
                axis.plot(wall[:, 0], wall[:, column], color=method(name).colour, linewidth=1.2, zorder={"nanbu": 2.5, "bird-batches": 2.8, "hdsmc-3": 3.2}[name])
        x, y = published(label, quantity)
        if quantity == "C_P":
            y = y + OF_THE_STREAM
        pick = np.unique(np.searchsorted(x, np.arange(2, 180, 9)).clip(0, len(x) - 1))
        axis.plot(x[pick], y[pick], linestyle="none", marker="o", markersize=2.7, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=0.65, zorder=6)
    axis.set_xlim(0, 180)
    axis.set_ylim(0, None)
    plain(axis, "x", [0, 45, 90, 135, 180], ["0°", "45°", "90°", "135°", "180°"])
    plain(axis, "y", {"C_P": [0, 1, 2], "C_F": [0, 0.2, 0.4], "C_H": [0, 0.2, 0.4]}[quantity], {"C_P": ["0", "1", "2"]}.get(quantity, ["0", "0.2", "0.4"]))
    axis.set_xlabel("angle from the front")
    for label, spot in {"C_P": ((0.25, (36, 1.66)), (0.01, (3, 0.93))), "C_F": ((0.25, (70, 0.385)), (0.05, (36, 0.150)), (0.01, (40, 0.050))), "C_H": ((0.25, (43, 0.47)), (0.05, (3, 0.212)), (0.01, (3, 0.070)))}[quantity]:
        if (label, "hdsmc-3") in every:
            words(axis, "Kn %g" % label, spot, INK, SIZE - 0.6, ha="left")
    if quantity == "C_P":
        axis.plot([86], [1.73], linestyle="none", marker="o", markersize=2.7, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=0.65)
        words(axis, "published", (97, 1.73), INK, SIZE - 0.6, ha="left", va="center_baseline")
        axis.plot([80, 92], [1.45, 1.45], color=THIRD, linewidth=1.3)
        words(axis, "here, all three\nschemes as one", (97, 1.34), INK, SIZE - 0.6, ha="left", linespacing=1.2)
    title(axis, letter, words_)


def the_change(axis, runs, name, letter, words_, most):
    x, y = grid(1100, 0.0)
    other, bird = Field(runs[name]).at("temperature", x, y, 2.0), Field(runs["bird-batches"]).at("temperature", x, y, 2.0)
    change = other - bird
    largest = np.nanmax(np.abs(change))
    print("  %s: the temperature changes by %.2f at most, %.3f in the root of the mean square" % (name, largest, math.sqrt(np.nanmean(change**2))))
    painted(axis, x[0], y[:, 0], change, SIGNED, -most, most)
    levels(axis, x[0], y[:, 0], bird, [2, 8, 14, 20, 26, 31], colour=mixed(NAVY, "#ffffff", 0.55), width=0.4)
    body(axis, False)
    of_the_map(axis, 0.0)
    words(axis, "%.2f at most" % largest, (RIGHT - 0.12, 0.28), INK, SIZE - 0.6, ha="right", rim="white")
    title(axis, letter, words_)


def the_totals(axis, every):
    rows = [(label, key) for label, _ in DENSITIES for key in ("drag", "heat")]
    axis.grid(False, axis="y")
    spots = []
    for k, (label, key) in enumerate(rows):
        y = -(k + 0.45 * (k // 2))
        spots.append(y)
        if key == "drag":
            axis.annotate("Kn %s" % label, (0, y - 0.5), xycoords=("axes fraction", "data"), xytext=(-24, 0), textcoords="offset points", fontsize=SIZE - 0.8, color=SOFT, ha="right", va="center")
        for j, name in enumerate(("bird-batches", "nanbu", "hdsmc-3")):
            some = every.get((label, name))
            if some:
                values = [100.0 * (r["%s_over_the_published" % key] - 1.0) for r in some]
                relative = [100.0 * (r["its_error"] / r["drag_coefficient"] if key == "drag" else r["error_of_the_heat"] / r["heat_at_the_front"]) for r in some]
                axis.errorbar([sum(values) / len(values)], [y + 0.2 * (1 - j)], xerr=[math.sqrt(sum(e * e for e in relative)) / len(values)], elinewidth=0.8, zorder=4, **method(name).points(3.5))
    axis.axvline(0.0, color=INK, linewidth=0.7, zorder=1.2)
    axis.set_xlim(-5.0, 1.0)
    axis.set_ylim(spots[-1] - 0.7, 0.7)
    plain(axis, "y", spots, [key for _, key in rows])
    axis.tick_params(axis="y", labelsize=SIZE - 0.9)
    plain(axis, "x", [-4, -2, 0], ["−4%", "−2%", "0"])
    title(axis, "h", "off the published")


def main():
    every = load("stream-H100-*.json")
    runs = {kind[1]: some for kind, some in every.items() if kind[0] == SHOWN}
    longer = {kind[2]: some for kind, some in every.items() if kind[0] == "longer" and kind[1] == 0.04}
    every = {kind: some for kind, some in every.items() if kind[0] != "longer"}
    figure = plt.figure(figsize=(FULL, 1.015 * FULL))
    the_flow(figure, put(figure, 0.030, 0.030, 0.520, 0.520 * 5.5 / 6.7), runs["hdsmc-3"])
    bar(figure, 0.567, 0.045, 0.0125, 0.165, VIOLET, "", "", upright=True, ticks=[((math.log10(v) + 1.0) / 2.6, "%g" % v) for v in (0.1, 0.3, 1, 3, 10, 30)])
    bar(figure, 0.567, 0.275, 0.0125, 0.165, EMBER, "", "", upright=True, ticks=[(v / 36.0, "%g" % v) for v in (0, 10, 20, 30)])
    the_way_to_the_front(put(figure, 0.690, 0.030, 0.288, 0.520 * 5.5 / 6.7), runs)
    for k, (quantity, letter, text) in enumerate((("C_P", "c", "pressure on the wall"), ("C_F", "d", "friction along it"), ("C_H", "e", "heat into it"))):
        along_the_wall(put(figure, 0.030 + 0.336 * k, 0.562, 0.276, 0.170), every, quantity, letter, text)
    for k, (name, letter, text) in enumerate((("nanbu", "f", "what Nanbu's step changes"), ("hdsmc-3", "g", "what H-DSMC 3's step changes"))):
        the_change(put(figure, 0.030 + 0.352 * k, 0.822, 0.318, 0.318 * 2.75 / 6.7), longer, name, letter, text, 0.15)
    bar(figure, 0.303, 0.983, 0.125, 0.0105, SIGNED, "0.15 colder than Bird's", "0.15 warmer")
    the_totals(put(figure, 0.815, 0.822, 0.175, 0.150), every)
    save(figure, "cylinder")


if __name__ == "__main__":
    main()
