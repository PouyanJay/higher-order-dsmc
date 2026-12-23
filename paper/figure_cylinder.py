"""Argon at Mach 10 past a cylinder: figures/cylinder.pdf.

    uv run python figure_cylinder.py

(a) The density (above the axis) and the temperature (below it) about the
cylinder, with the paths of the gas, by H-DSMC of the third order. (b) The
density, the temperature and the speed on the way to the front of the
cylinder. (c) to (e) The pressure, the friction and the heat that the wall
is given, from the front to the rear, against the calculation that
Lofthouse (2008) published, at three densities of the stream, with the
curves of Bird's scheme, Nanbu's and H-DSMC's on each other. (f) and (g)
What the step of Nanbu's scheme and that of H-DSMC change in the
temperature, against Bird's scheme, at a step four times as long as that
of the other panels. (h) The drag and the heat at the front against the
published ones. The flow is in two dimensions and the
lower half is the mirror image of the upper (gpu/stream.py, blocks C1, C3
and C4 of gpu/stream_matrix.py).
"""

import math
import os
import sys

import numpy as np
from matplotlib.patches import Circle
from matplotlib.ticker import FixedLocator, FuncFormatter

import shock_data
import stored
import style
from style import BOLD, HEAT, INK, QUIET, SIGNED, TWO, badge, glow, headline, method, mixed, plt, save

NAMES = ("density", "speed_along", "speed_across", "temperature", "mach")
SHOWN = 0.05


PICTURES = np.load(os.path.join(os.path.dirname(style.HERE), "results", "gpu", "stream-pictures.npz"))


def name_of(run):
    """The scheme of a run without the parts of its step."""
    words = run["contestant"].split("-")
    return run["contestant"] if words[0] == "bird" else "nanbu" if words[0] == "nanbu" else "-".join(words[:2])


class Field:
    """The field of some runs, the mean of their seeds, as
    gpu/stream_pictures.py keeps it, on the places of a picture. The cells are those
    of gpu/stream.py: columns along rays, thin at the wall."""

    def __init__(self, runs):
        how = runs[0]["laid_out"]
        self.across, self.along, self.stretch = how["across"], how["along"], how["stretch"]
        self.centre = 0.5 * (how["rear"] - how["front"])
        self.circle = 0.5 * (how["rear"] + how["front"])
        rows = PICTURES["%g %g %s" % (runs[0]["label"], round(runs[0]["time_step"], 6), name_of(runs[0]))].astype(float)
        self.rows = rows.reshape(self.along, self.across, len(NAMES))

    def ray(self, angle):
        return self.centre * np.cos(angle) + np.sqrt(self.circle**2 - (self.centre * np.sin(angle)) ** 2) - 1.0

    def at(self, name, x, y, soft=0.0):
        """The quantity at places in radii of the cylinder, between the
        middles of the cells; nothing inside the cylinder. Upstream of the
        circle that is followed it is that of the stream."""
        values = self.rows[:, :, NAMES.index(name)]
        if soft:
            values = softened(values, soft)
        r, angle = np.hypot(x, y), np.arctan2(np.abs(y), x)
        share = (r - 1.0) / self.ray(angle)
        row = np.log1p(np.clip(share, 0.0, 1.0) * (math.exp(self.stretch) - 1.0)) / self.stretch * self.across - 0.5
        column = angle / math.pi * self.along - 0.5
        i = np.clip(np.floor(column).astype(int), 0, self.along - 2)
        j = np.clip(np.floor(row).astype(int), 0, self.across - 2)
        p, q = np.clip(column - i, 0, 1), np.clip(row - j, 0, 1)
        out = (1 - p) * ((1 - q) * values[i, j] + q * values[i, j + 1]) + p * ((1 - q) * values[i + 1, j] + q * values[i + 1, j + 1])
        stream = {"density": 1.0, "temperature": 1.0, "speed_along": 12.858, "speed_across": 0.0, "mach": 9.96}[name]
        out = np.where(share > 1.0, np.where(x < 0.0, stream, np.nan), out)
        return np.where(r < 1.0, np.nan, out)

    def to_the_front(self, name, over=3):
        """From the circle to the front of the cylinder: the places and the
        quantity, the mean of the columns next to the axis."""
        j = np.arange(self.across) + 0.5
        share = np.expm1(self.stretch * j / self.across) / math.expm1(self.stretch)
        return -1.0 - share * self.ray(np.pi), np.nanmean(self.rows[-over:, :, NAMES.index(name)], axis=0)


def softened(values, wide):
    """Each cell joined with those beside it."""
    at = np.arange(-int(3 * wide) - 1, int(3 * wide) + 2)
    weights = np.exp(-0.5 * (at / wide) ** 2)
    for axis in (0, 1):
        known = np.isfinite(values).astype(float)
        filled = np.where(known > 0, values, 0.0)
        spread = lambda v: np.apply_along_axis(lambda line: np.convolve(np.pad(line, len(at) // 2, mode="edge"), weights, mode="valid"), axis, v)
        values = spread(filled) / np.maximum(spread(known), 1e-9)
    return values


def places(left, right, high, many=900):
    x = np.linspace(left, right, many)
    y = np.linspace(-high, high, max(2, int(many * 2 * high / (right - left))))
    return np.meshgrid(x, y)


def the_body(axis):
    axis.add_patch(Circle((0, 0), 1.0, facecolor="#20242e", edgecolor="white", linewidth=1.0, zorder=6))
    axis.set_aspect("equal")
    axis.grid(False)
    axis.set_xticks([])
    axis.set_yticks([])
    for side in axis.spines.values():
        side.set_visible(False)


def the_flow(figure, axis, run):
    field = Field(run)
    left, right, high = -2.35, 4.35, 2.75
    x, y = places(left, right, high)
    density, warm = field.at("density", x, y, 0.8), field.at("temperature", x, y, 0.8)
    up = y >= 0
    box = (left, right, -high, high)
    above = axis.imshow(np.where(up, np.log10(density), np.nan), extent=box, origin="lower", cmap=DENSITY, vmin=-1.0, vmax=1.5, interpolation="bilinear", zorder=1)
    below = axis.imshow(np.where(~up, warm, np.nan), extent=box, origin="lower", cmap=HEAT, vmin=0.0, vmax=34.0, interpolation="bilinear", zorder=1)
    axis.contour(x, np.where(up, y, np.nan), np.log10(density), levels=np.log10([1.2, 2, 4, 8]), colors=["white"], linewidths=0.5, linestyles="solid", zorder=2, alpha=0.8)
    axis.contour(x, np.where(~up, y, np.nan), warm, levels=[2, 8, 16, 24, 30], colors=[mixed(INK, "#ffffff", 0.2)], linewidths=0.4, linestyles="solid", zorder=2, alpha=0.6)
    u, v = field.at("speed_along", x, y, 1.0), field.at("speed_across", x, y, 1.0) * np.where(up, 1.0, -1.0)
    step = 6
    starts = np.array([(left + 0.02, h) for h in (0.12, 0.5, 0.95, 1.5, 2.1)])
    starts = np.concatenate([starts, starts * (1, -1)])
    axis.streamplot(x[0, ::step], y[::step, 0], np.nan_to_num(u[::step, ::step]), np.nan_to_num(v[::step, ::step]), start_points=starts, color=mixed(INK, "#ffffff", 0.15),
                    linewidth=0.6, arrowsize=0.6, density=8, integration_direction="forward", broken_streamlines=False, zorder=3)
    the_body(axis)
    axis.plot([left, right], [0, 0], color="white", linewidth=1.2, zorder=5)
    axis.set_xlim(left, right)
    axis.set_ylim(-high, high)
    axis.text(left + 0.12, high - 0.16, "density", fontfamily=BOLD, fontsize=8.0, color=INK, va="top", zorder=7)
    axis.text(left + 0.12, -high + 0.16, "temperature", fontfamily=BOLD, fontsize=8.0, color=INK, va="bottom", zorder=7)
    for image, place, ticks, labels in (
        (above, [1.018, 0.53, 0.022, 0.44], np.log10([0.1, 0.3, 1, 3, 10, 30]), ["0.1", "0.3", "1", "3", "10", "30"]),
        (below, [1.018, 0.03, 0.022, 0.44], [0, 10, 20, 30], ["0", "10", "20", "30"]),
    ):
        bar = figure.colorbar(image, cax=axis.inset_axes(place))
        bar.outline.set_visible(False)
        bar.set_ticks(ticks)
        bar.set_ticklabels(labels)
        bar.ax.tick_params(length=0, pad=3, labelsize=6.6)
    headline(axis, "a", "Argon at Mach 10 past a cylinder", "H-DSMC of order 3. Density and temperature over those of the stream")


def the_way_to_the_front(axis, runs):
    """Each over its largest: the temperature over that of the stream
    brought to rest, the speed over the stream's, the density over 60."""
    ends = {"temperature": ("temperature", style.NANBU, (-1.475, 0.80), "center"), "speed_along": ("speed", style.THIRD, (-2.12, 0.885), "right"), "density": ("density", style.FOURTH, (-1.40, 0.125), "right")}
    third, bird = Field(runs["hdsmc-3"]), Field(runs["bird-batches"])
    for name, (words, colour, spot, ha) in ends.items():
        x, y = third.to_the_front(name)
        top = {"temperature": 34.07, "speed_along": 12.858, "density": 60.0}[name]
        glow(axis, x, y / top, colour, 1.6, strength=0.7)
        x, y = bird.to_the_front(name)
        many = np.interp(np.linspace(-2.55, -1.003, 26), x[::-1], (y / top)[::-1])
        axis.plot(np.linspace(-2.55, -1.003, 26), many, linestyle="none", zorder=5, **method("bird-batches").points(2.6))
        axis.annotate(words, spot, fontsize=7.0, fontfamily=style.MEDIUM, color=mixed(colour, INK, 0.25), ha=ha, va="center", zorder=7, bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.6))
    axis.plot([-2.52], [0.60], linestyle="none", zorder=5, **method("bird-batches").points(3.2))
    axis.text(-2.43, 0.60, "Bird", fontsize=6.8, va="center_baseline")
    axis.plot([-2.56, -2.48], [0.52, 0.52], color=INK, linewidth=1.6)
    axis.text(-2.43, 0.52, "H-DSMC 3", fontsize=6.8, va="center_baseline")
    axis.set_xlim(-2.6, -1.0)
    axis.set_ylim(0, 1.04)
    axis.xaxis.set_major_locator(FixedLocator([-2.5, -2.0, -1.5, -1.0]))
    axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "wall" if v == -1.0 else "%g" % (-1.0 - v)))
    axis.set_xlabel("Distance from the front, in radii")
    axis.yaxis.set_major_locator(FixedLocator([0, 0.5, 1]))
    headline(axis, "b", "On the way to the front", "Each over its largest")


def published(label, quantity):
    rows = shock_data.measured("cylinder_argon_M10_surface_lofthouse2008")
    points = sorted((float(r["angle_deg"]), float(r["value"])) for r in rows if r["quantity"] == quantity and abs(float(r["kn_label"]) - label) < 1e-9)
    return np.array(points).T


def along_the_wall(axis, every, quantity, letter, title, under):
    column = {"C_P": 1, "C_F": 2, "C_H": 3}[quantity]
    for label, _ in DENSITIES:
        if (label, "hdsmc-3") not in every:
            continue
        for name in ("nanbu", "bird-batches", "hdsmc-3"):
            some = every.get((label, name))
            if not some:
                continue
            m = method(name)
            wall = np.mean([np.array(r["wall"]) for r in some], axis=0)
            wide = max(1, len(wall) // 90)
            wall = wall[: len(wall) // wide * wide].reshape(-1, wide, 4).mean(axis=1)
            glow(axis, wall[:, 0], wall[:, column], m.colour, 1.4, zorder={"1": 2.5, "B": 2.8, "3": 3.2}[m.badge], strength=0.5 if m.badge == "3" else 0.0)
        x, y = published(label, quantity)
        pick = np.unique(np.searchsorted(x, np.arange(2, 180, 9)).clip(0, len(x) - 1))
        axis.plot(x[pick], y[pick], linestyle="none", marker="o", markersize=3.2, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=0.8, zorder=6)
    axis.set_xlim(0, 180)
    axis.set_ylim(0, None)
    axis.xaxis.set_major_locator(FixedLocator([0, 45, 90, 135, 180]))
    axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g°" % v))
    axis.set_xlabel("Angle from the front")
    for label, spot in {"C_P": ((0.25, (36, 1.62)), (0.01, (5, 1.02))), "C_F": ((0.25, (71, 0.385)), (0.05, (35, 0.153)), (0.01, (40, 0.055))), "C_H": ((0.25, (45, 0.46)), (0.05, (4, 0.215)), (0.01, (4, 0.085)))}[quantity]:
        if (label, "hdsmc-3") in every:
            axis.annotate("Kn %g" % label, spot, fontsize=6.8, fontfamily=style.MEDIUM, color=INK, va="center")
    if quantity == "C_P":
        axis.plot([88], [1.80], linestyle="none", marker="o", markersize=3.2, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=0.8)
        axis.text(95, 1.80, "Lofthouse 2008", fontsize=6.8, va="center_baseline")
        axis.plot([83, 93], [1.58, 1.58], color=style.THIRD, linewidth=1.6)
        axis.text(98, 1.58, "here: all three", fontsize=6.8, va="center_baseline")
        axis.text(98, 1.40, "schemes, as one", fontsize=6.8, va="center_baseline")
    headline(axis, letter, title, under)


def the_totals(axis, every):
    """The drag and the heat at the front, less the published, in
    hundredths of them."""
    rows = [(label, key, words) for label, _ in DENSITIES for key, words in (("drag", "drag"), ("heat", "heat"))]
    for k, (label, key, words) in enumerate(rows):
        y = -(k + 0.55 * (k // 2))
        if key == "drag":
            axis.text(-7.25, y + 0.62, "Kn %s" % label, fontsize=6.6, color=QUIET, va="center_baseline")
        axis.text(-7.25, y, words, fontsize=7.0, va="center_baseline")
        for j, name in enumerate(("bird-batches", "nanbu", "hdsmc-3")):
            some = every.get((label, name))
            if not some:
                continue
            values = [100.0 * (r["%s_over_the_published" % key] - 1.0) for r in some]
            relative = [100.0 * (r["its_error"] / r["drag_coefficient"] if key == "drag" else r["error_of_the_heat"] / r["heat_at_the_front"]) for r in some]
            mean, error = sum(values) / len(values), math.sqrt(sum(e * e for e in relative)) / len(values)
            print("  density %s, %s, %s: %+.2f%% ± %.2f%%" % (label, words, name, mean, error))
            axis.errorbar([mean], [y + 0.16 * (1 - j)], xerr=[error], elinewidth=0.9, zorder=4, **method(name).points(4.2))
    axis.axvline(0.0, color=INK, linewidth=0.9, zorder=1.2)
    axis.set_xlim(-5.0, 1.0)
    axis.set_ylim(-6.7, 0.9)
    axis.yaxis.set_major_locator(FixedLocator([]))
    axis.xaxis.set_major_locator(FixedLocator([-4, -2, 0]))
    axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%+g%%" % v if v else "0"))
    headline(axis, "h", "Off the published", "Drag, heat at the front", left=-28.0)


def the_change(axis, runs, name, letter, title, most):
    left, right, high = -2.35, 4.35, 2.75
    x, y = places(left, right, high, 600)
    keep = y[:, 0] >= 0
    x, y = x[keep], y[keep]
    other, bird = Field(runs[name]).at("temperature", x, y, 2.0), Field(runs["bird-batches"]).at("temperature", x, y, 2.0)
    change = other - bird
    image = axis.imshow(change, extent=(left, right, 0, high), origin="lower", cmap=SIGNED, vmin=-most, vmax=most, interpolation="bilinear", zorder=1)
    axis.contour(x, y, bird, levels=[2, 8, 16, 24, 30], colors=[(0.1, 0.12, 0.17, 0.28)], linewidths=0.5, linestyles="solid", zorder=2)
    the_body(axis)
    axis.set_xlim(left, right)
    axis.set_ylim(0, high)
    m = method(name)
    print("  %s: the temperature changes by %.2f at most, %.3f in the root of the mean square" % (name, np.nanmax(np.abs(change)), math.sqrt(np.nanmean(change**2))))
    headline(axis, letter, title, "Temperature less that of Bird's, a step of 0.04")
    return image


DENSITY = style._map("density", "#0c1e33", "#1d4f6e", "#2f8f9d", "#f4f6f8", "#f0b45c", "#d9603b", "#7a1f3d")
DENSITIES = ((0.25, "0.25"), (0.05, "0.05"), (0.01, "0.01"))


def load(*patterns):
    every = {}
    for run in stored.card(*patterns):
        name = name_of(run)
        if run["block"] in ("C1", "C3", "C4"):
            every.setdefault((run["label"], name), []).append(run)
        elif run["block"] == "C5":
            every.setdefault(("longer", round(run["time_step"], 6), name), []).append(run)
    return every


def main(*patterns):
    every = load(*(patterns or ("stream-H100-*.json",)))
    runs = {kind[1]: some for kind, some in every.items() if kind[0] == SHOWN}
    longer = {kind[2]: some for kind, some in every.items() if kind[0] == "longer" and kind[1] == 0.04}
    every = {kind: some for kind, some in every.items() if kind[0] != "longer"}
    figure = plt.figure(figsize=(TWO, 1.18 * TWO))
    wide, high = figure.get_size_inches()
    picture = figure.add_axes([0.03, 0.545, 0.560, 0.560 * wide / high * 5.5 / 6.7])
    the_flow(figure, picture, runs["hdsmc-3"])
    the_way_to_the_front(figure.add_axes([0.735, 0.595, 0.250, 0.300]), runs)
    middle = figure.add_gridspec(1, 3, left=0.072, right=0.985, bottom=0.295, top=0.465, wspace=0.30)
    along_the_wall(figure.add_subplot(middle[0]), every, "C_P", "c", "Pressure on the wall", "Over ½ ρU²")
    along_the_wall(figure.add_subplot(middle[1]), every, "C_F", "d", "Friction along it", "Over ½ ρU²")
    along_the_wall(figure.add_subplot(middle[2]), every, "C_H", "e", "Heat into it", "Over ½ ρU³")
    if "nanbu" in runs:
        side, most = 0.345, 0.2
        for left, name, letter, title in ((0.03, "nanbu", "f", "Nanbu's step"), (0.40, "hdsmc-3", "g", "H-DSMC's, third order")):
            axis = figure.add_axes([left, 0.050, side, side * wide / high * 2.75 / 6.7])
            image = the_change(axis, longer, name, letter, title, most)
        bar = figure.colorbar(image, cax=figure.add_axes([0.2875, 0.030, 0.20, 0.0065]), orientation="horizontal")
        bar.outline.set_visible(False)
        bar.set_ticks([-most, 0, most])
        bar.set_ticklabels(["%g colder" % most, "0", "%g warmer" % most])
        bar.ax.tick_params(length=0, pad=2, labelsize=6.6)
        the_totals(figure.add_axes([0.83, 0.045, 0.155, 0.125]), every)
    save(figure, "cylinder")


if __name__ == "__main__":
    main(*sys.argv[1:])
