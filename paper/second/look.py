"""The look of the second set of figures.

White paper, pale violet-blue shapes with thin dark lines, a few strong
colours, words set where the thing is. Solids stand in a soft light
(light.py). A plot has a pale ground with white lines on it and no frame.
The letters are those of the second version of the paper: Linux Biolinum,
with Linux Libertine's italic for the mathematics.

The numbers come from the same files, through the same functions, as those
of the first set: the scripts beside this folder are read and not changed.
"""

import math
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: F401  (for the figures)

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
ROOT = os.path.dirname(PAPER)
OUT = os.path.join(PAPER, "figures-2")
sys.path.insert(0, PAPER)

import style as first  # noqa: E402  (the first set: only its tables of methods are used)

MM = 1.0 / 25.4
FULL = 172.0 * MM  # the breadth of the text

# ---- letters ----
FONTS = ("LinBiolinum_R", "LinBiolinum_RI", "LinBiolinum_RB", "LinLibertine_R", "LinLibertine_RI")


def letters():
    """The fonts of TeX Live as TrueType, which is what a PDF of matplotlib
    can hold as type."""
    from fontTools.pens.cu2quPen import Cu2QuPen
    from fontTools.pens.ttGlyphPen import TTGlyphPen
    from fontTools.ttLib import TTFont, newTable

    to = os.path.join(HERE, ".cache", "fonts")
    os.makedirs(to, exist_ok=True)
    for name in FONTS:
        path = os.path.join(to, name + ".ttf")
        if not os.path.exists(path):
            finder = next((p for p in ("/Library/TeX/texbin/kpsewhich", "kpsewhich") if os.path.exists(p) or "/" not in p))
            source = subprocess.run([finder, name + ".otf"], capture_output=True, text=True, check=True).stdout.strip()
            font = TTFont(source)
            glyphs, order = font.getGlyphSet(), font.getGlyphOrder()
            drawn = {}
            for glyph in order:
                pen = TTGlyphPen(glyphs)
                glyphs[glyph].draw(Cu2QuPen(pen, 1.0, reverse_direction=True))
                drawn[glyph] = pen.glyph()
            font["loca"] = newTable("loca")
            font["glyf"] = glyf = newTable("glyf")
            glyf.glyphOrder, glyf.glyphs = order, drawn
            del font["CFF "]
            glyf.compile(font)
            m = font["maxp"]
            m.tableVersion = 0x00010000
            m.maxZones = 1
            m.maxTwilightPoints = m.maxStorage = m.maxFunctionDefs = m.maxInstructionDefs = m.maxStackElements = m.maxSizeOfInstructions = 0
            m.maxComponentElements = max([len(g.components) if hasattr(g, "components") else 0 for g in drawn.values()])
            m.compile(font)
            font["post"].formatType = 2.0
            font["post"].extraNames, font["post"].mapping, font["post"].glyphOrder = [], {}, order
            font.sfntVersion = "\x00\x01\x00\x00"
            for table in ("GSUB", "GPOS", "GDEF", "FFTM", "VORG"):
                if table in font:
                    del font[table]
            font.save(path)
        font_manager.fontManager.addfont(path)


letters()
SANS, SERIF = "Linux Biolinum O", "Linux Libertine O"

# ---- colours ----
INK, SOFT, GROUND = "#15151d", "#62637a", "#e9e9f3"
PERI = ["#f4f4fb", "#dfe0f4", "#c2c4eb", "#9b9fe0", "#6b70cf", "#4246ad", "#23256d"]
NAVY = PERI[6]
BIRD, CELLS, NANBU, SECOND, THIRD = "#1f2030", "#9a9bad", "#f06a25", "#12977a", "#3a49dc"
FOURTH, FIFTH = "#c23fae", "#8c6a14"
RED, GOLD = "#df3140", "#f5b52e"


def ramp(name, *colours):
    return LinearSegmentedColormap.from_list(name, colours, N=1024)


NIGHT = ramp("night", "#17123f", "#4a1a80", "#a22a86", "#e5484d", "#fb8f2c", "#fdd04a", "#fdf6b8")
DAWN = ramp("dawn", "#ffffff", "#e3e4f6", "#bcbfec", "#8d86da", "#8a4fbf", "#c23d8f", "#ec5c46", "#fb9a33", "#fddc6a")
VIOLET = ramp("violet", "#ffffff", *PERI[1:], "#12133f")
EMBER = ramp("ember", "#ffffff", "#fff3d6", "#fdd48a", "#fa9f43", "#ea5a45", "#b02668", "#5a1560", "#260a3a")
PLUM = ramp("plum", "#ffffff", "#eceafa", "#cfc9f2", "#a99be6", "#8a5fcf", "#8a2f9f", "#5f1268", "#2c0a3c")
SIGNED = ramp("signed", "#1d2a9c", "#4358e6", "#a5b0f4", "#f6f6fa", "#f6b0a6", "#e4483f", "#8d1520")


def mixed(colour, other="#ffffff", share=0.5):
    a, b = np.array(to_rgb(colour)), np.array(to_rgb(other))
    return tuple(a * (1.0 - share) + b * share)


class Method:
    def __init__(self, name, colour, marker, hollow=False):
        self.name, self.colour, self.marker, self.hollow = name, colour, marker, hollow
        self.word = mixed(colour, INK, 0.22)

    def points(self, size=3.6, **more):
        return {**dict(
            linestyle="none", color=self.colour, marker=self.marker, markersize=size * {"s": 0.88, "^": 1.1, "v": 1.1, "D": 0.82, "p": 1.1}.get(self.marker, 1.0),
            markeredgewidth=0.9 if self.hollow else 0.45, markerfacecolor="white" if self.hollow else self.colour,
            markeredgecolor=self.colour if self.hollow else "white"), **more}


METHODS = {
    "bird-batches": Method("Bird", BIRD, "s"),
    "bird-cells": Method("Bird, one thread to a cell", CELLS, "s", True),
    "nanbu": Method("Nanbu", NANBU, "^"),
    "hdsmc-2": Method("H-DSMC 2", SECOND, "v"),
    "hdsmc-3": Method("H-DSMC 3", THIRD, "o"),
    "hdsmc-4": Method("H-DSMC 4", FOURTH, "D"),
    "hdsmc-5": Method("H-DSMC 5", FIFTH, "p"),
    "stages-2": Method("Runge-Kutta 2", SECOND, "v", True),
    "stages-3": Method("Runge-Kutta 3", THIRD, "o", True),
}


def method(name):
    name = {"bird": "bird-batches", "hdsmc-1": "nanbu"}.get(name, name)
    if name in METHODS:
        return METHODS[name]
    words = name.split("-")
    return METHODS["nanbu" if words[0] == "nanbu" else "-".join(words[:2])]


SIZE = 8.2


def settle():
    """Puts this look in the place of the first set's, which `style` has
    brought with it."""
    plt.rcdefaults()
    plt.rcParams.update({
        "font.family": [SANS], "font.size": SIZE, "axes.labelsize": SIZE, "xtick.labelsize": SIZE - 0.7, "ytick.labelsize": SIZE - 0.7,
        "mathtext.fontset": "custom", "mathtext.rm": SANS, "mathtext.it": SERIF + ":italic", "mathtext.bf": SANS + ":bold", "mathtext.sf": SANS, "mathtext.cal": SERIF + ":italic", "mathtext.tt": SANS,
        "mathtext.fallback": "stix", "axes.unicode_minus": True,
        "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
        "axes.facecolor": GROUND, "axes.grid": True, "grid.color": "white", "grid.linewidth": 0.9, "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "axes.spines.bottom": False,
        "xtick.major.size": 0.0, "ytick.major.size": 0.0, "xtick.minor.size": 0.0, "ytick.minor.size": 0.0,
        "xtick.major.pad": 3.0, "ytick.major.pad": 3.0, "axes.labelpad": 2.6, "axes.linewidth": 0.7,
        "lines.linewidth": 1.15, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round", "errorbar.capsize": 0.0,
        "pdf.fonttype": 42, "savefig.dpi": 450, "figure.facecolor": "white", "legend.frameon": False,
    })


settle()


def title(axis, letter, words, under=None, up=4.0, at=0.5):
    """What a panel shows, in the middle above it, with its letter."""
    put = dict(xycoords=("axes fraction", "axes fraction"), textcoords="offset points", ha="center", va="baseline", annotation_clip=False)
    if under:
        axis.annotate(under, (at, 1.0), xytext=(0, up), fontsize=SIZE - 0.7, color=SOFT, **put)
        up += 9.6
    axis.annotate(("(%s) " % letter if letter else "") + words, (at, 1.0), xytext=(0, up), fontsize=SIZE + 0.6, color=INK, **put)


def words(axis, text, at, colour=INK, size=None, rim=None, **more):
    """Words on the drawing. `rim` is the colour of what lies under them
    where a line passes there."""
    more.setdefault("ha", "center")
    more.setdefault("va", "center")
    if rim:
        more["path_effects"] = [effects.withStroke(linewidth=1.6, foreground=rim)]
    return axis.text(at[0], at[1], text, color=colour, fontsize=size or SIZE, zorder=more.pop("zorder", 9), **more)


def beside(axis, text, at, away, colour=INK, size=None, ha="left", va="center", rim=None, **more):
    """Words a few points away from a place of the data."""
    if rim:
        more["path_effects"] = [effects.withStroke(linewidth=1.6, foreground=rim)]
    return axis.annotate(text, at, xytext=away, textcoords="offset points", color=colour, fontsize=size or SIZE - 0.3, ha=ha, va=va, annotation_clip=False, zorder=9, **more)


def leader(axis, text, at, to, colour=INK, size=None, bend=0.0, head=False, gap=1.0, line=None, **more):
    """Words, and a thin line from them to what they name."""
    more.setdefault("ha", "center")
    more.setdefault("va", "center")
    return axis.annotate(
        text, at, xytext=to, color=colour, fontsize=size or SIZE, annotation_clip=False, zorder=10,
        arrowprops=dict(arrowstyle="-|>,head_length=0.28,head_width=0.12" if head else "-", color=line or INK, linewidth=0.6, shrinkA=gap, shrinkB=0, connectionstyle="arc3,rad=%g" % bend), **more)


def arrow(axis, a, b, colour=INK, width=0.9, bend=0.0, size=6.0, **more):
    p = FancyArrowPatch(a, b, arrowstyle="-|>,head_length=0.55,head_width=0.24", mutation_scale=size, color=colour, linewidth=width, connectionstyle="arc3,rad=%g" % bend, shrinkA=0, shrinkB=0, zorder=more.pop("zorder", 9), clip_on=False, **more)
    axis.add_patch(p)
    return p


def names(axis, entries, at, gap=10.0, ha="left", size=None, mark=True, across=0.0, coords="axes fraction"):
    """A short list of methods, each with its mark, one under another (or
    one beside another, `across` points apart)."""
    for k, entry in enumerate(entries):
        name, text = entry if isinstance(entry, tuple) else (entry, None)
        m = method(name) if isinstance(name, str) else name
        dx, dy = (k * across, 0.0) if across else (0.0, -k * gap)
        if mark:
            p = m.points(3.9)
            axis.annotate("", at, xycoords=coords, xytext=(dx, dy), textcoords="offset points", annotation_clip=False)
            t = matplotlib.transforms.offset_copy(axis.transAxes if coords == "axes fraction" else axis.transData, fig=axis.figure, x=dx, y=dy, units="points")
            axis.plot([at[0]], [at[1]], transform=t, clip_on=False, zorder=10, **p)
        axis.annotate(text or m.name, at, xycoords=coords, xytext=(dx + (5.2 if ha == "left" else -5.2) * mark, dy - 0.3), textcoords="offset points", color=m.word, fontsize=size or SIZE - 0.3, ha=ha, va="center_baseline", annotation_clip=False, zorder=10)


def capsule(figure, place, colours, low, high, label=None, upright=False, ticks=None, edge=True):
    """A bar of colours with round ends and its two values beside it."""
    axis = figure.add_axes(place)
    axis.axis("off")
    grad = np.linspace(0, 1, 512)
    axis.imshow(grad[:, None] if upright else grad[None, :], aspect="auto", cmap=colours, extent=(0, 1, 0, 1), origin="lower", interpolation="bilinear")
    box = axis.get_window_extent()
    broad, tall = box.width, box.height
    round_ = 0.5 * min(broad, tall)
    patch = FancyBboxPatch((0, 0), 1, 1, boxstyle="square,pad=0", transform=axis.transAxes)
    from matplotlib.path import Path

    rx, ry, k = round_ / broad, round_ / tall, 0.5523
    v = [(rx, 0), (1 - rx, 0), (1 - rx + k * rx, 0), (1, ry - k * ry), (1, ry), (1, 1 - ry), (1, 1 - ry + k * ry), (1 - rx + k * rx, 1), (1 - rx, 1), (rx, 1), (rx - k * rx, 1), (0, 1 - ry + k * ry), (0, 1 - ry), (0, ry), (0, ry - k * ry), (rx - k * rx, 0), (rx, 0)]
    c = [Path.MOVETO, Path.LINETO] + [Path.CURVE4] * 3 + [Path.LINETO] + [Path.CURVE4] * 3 + [Path.LINETO] + [Path.CURVE4] * 3 + [Path.LINETO] + [Path.CURVE4] * 3
    from matplotlib.patches import PathPatch

    patch = PathPatch(Path(v, c), transform=axis.transAxes, facecolor="none", edgecolor=INK if edge else "none", linewidth=0.45, clip_on=False, zorder=5)
    axis.add_patch(patch)
    axis.images[0].set_clip_path(patch)
    axis.set_xlim(0, 1)
    axis.set_ylim(0, 1)
    put = dict(xycoords="axes fraction", textcoords="offset points", fontsize=SIZE - 0.8, annotation_clip=False)
    if ticks is None:
        ticks = [(0.0, low), (1.0, high)]
        if not upright:
            axis.annotate(low, (0, 0.5), xytext=(-3, -0.3), ha="right", va="center_baseline", **put)
            axis.annotate(high, (1, 0.5), xytext=(3, -0.3), ha="left", va="center_baseline", **put)
            ticks = []
    for at, text in ticks:
        if upright:
            axis.annotate(text, (1, at), xytext=(3.5, 0), ha="left", va="center_baseline", **put)
        else:
            axis.annotate(text, (at, 0), xytext=(0, -2.5), ha="center", va="top", **put)
    if label:
        if upright:
            axis.annotate(label, (0, 1), xytext=(0, 5), ha="left", va="bottom", **put)
        else:
            axis.annotate(label, (0.5, 1), xytext=(0, 2.5), ha="center", va="bottom", **put)
    return axis


def plain(axis, which, ticks, labels=None):
    side = getattr(axis, which + "axis")
    side.set_major_locator(FixedLocator(ticks))
    side.set_minor_locator(NullLocator())
    if labels is None:
        side.set_major_formatter(FuncFormatter(lambda v, _: ("%g" % round(v, 6)).replace("-", "−")))
    else:
        side.set_major_formatter(FuncFormatter(lambda v, _: labels[int(np.argmin([abs(v - t) for t in ticks]))]))


def power(axis, which, low, high, every=1):
    """Powers of ten as the ticks."""
    plain(axis, which, [10.0 ** k for k in range(low, high + 1, every)], ["1" if k == 0 else "$10^{%d}$" % k for k in range(low, high + 1, every)])


def slope(axis, x, y, n, colour=SOFT, long=1.45, size=None, below=True):
    """A small triangle that says how steep a line is on a plot whose sides
    both grow by factors."""
    x2, y2 = x * long, y * long ** n
    axis.plot([x, x2, x2, x], [y, y, y2, y] if below else [y, y2, y2, y], color=colour, linewidth=0.6, zorder=6, solid_joinstyle="miter")
    if below:
        beside(axis, "%g" % n, (x2, math.sqrt(y * y2)), (2.4, 0), colour, size or SIZE - 1.0)


def flat(axis, equal=False):
    """A map: no grid, a thin frame and short ticks outside it."""
    axis.grid(False)
    axis.set_facecolor("white")
    for side in axis.spines.values():
        side.set_visible(True)
        side.set_linewidth(0.6)
        side.set_color(INK)
        side.set_zorder(8)
    axis.tick_params(length=2.2, width=0.6, pad=2.2)
    if equal:
        axis.set_aspect("equal")


def fine(x, y, z, times=4):
    """A field on an even grid, with more places between (Catmull and Rom's
    cubic), so that the map and its lines are smooth at the size of the
    page. At the middles of the cells the numbers stay what they were."""
    def along(values, axis):
        v = np.moveaxis(np.asarray(values, float), axis, 0)
        at = np.linspace(0, len(v) - 1, times * (len(v) - 1) + 1)
        k = np.minimum(at.astype(int), len(v) - 2)
        t = (at - k).reshape((-1,) + (1,) * (v.ndim - 1))
        p = np.concatenate([2 * v[:1] - v[1:2], v, 2 * v[-1:] - v[-2:-1]])
        a, b, c, d = p[k], p[k + 1], p[k + 2], p[k + 3]
        out = b + 0.5 * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)))
        return np.moveaxis(out, 0, axis)

    n, m = times * (len(x) - 1) + 1, times * (len(y) - 1) + 1
    return np.linspace(x[0], x[-1], n), np.linspace(y[0], y[-1], m), along(along(z, 0), 1)


def put(figure, left, top, wide, high):
    """Axes with their upper left corner at a place of the page, all in
    shares of the breadth of the figure."""
    broad, tall = figure.get_size_inches()
    tall /= broad
    return figure.add_axes([left, 1.0 - (top + high) / tall, wide, high / tall])


def bar(figure, left, top, wide, high, *more, **and_more):
    """A capsule at a place of the page, as `put` has it."""
    broad, tall = figure.get_size_inches()
    tall /= broad
    return capsule(figure, [left, 1.0 - (top + high) / tall, wide, high / tall], *more, **and_more)


def painted(axis, x, y, z, colours, low, high, **more):
    """The field as colour."""
    dx, dy = 0.5 * (x[1] - x[0]), 0.5 * (y[1] - y[0])
    return axis.imshow(z, extent=(x[0] - dx, x[-1] + dx, y[0] - dy, y[-1] + dy), origin="lower", aspect=more.pop("aspect", "auto"), cmap=colours, vmin=low, vmax=high, interpolation=more.pop("interpolation", "bilinear"), zorder=1, **more)


def levels(axis, x, y, z, at, text="%g", colour=INK, width=0.5, size=None, zorder=2.5):
    """Lines along which the field has the values `at`. Given as {value:
    place}, the value is written on its line near the place (or not, where
    the place is None)."""
    places = at if isinstance(at, dict) else {v: None for v in at}
    c = axis.contour(x, y, z, levels=sorted(places), colors=[colour], linewidths=width, linestyles="solid", zorder=zorder)
    form = text if callable(text) else (lambda v: text % v)
    for value, place in places.items():
        if place is not None:
            axis.clabel(c, levels=[value], fmt=form, inline=True, inline_spacing=2.5, fontsize=size or SIZE - 1.8, manual=[place], use_clabeltext=True, zorder=zorder + 0.1)
    return c


def save(figure, name):
    os.makedirs(OUT, exist_ok=True)
    figure.savefig(os.path.join(OUT, name + ".pdf"))
    figure.savefig(os.path.join(OUT, name + ".png"), dpi=300)
    plt.close(figure)
    print("figures-2/%s.pdf" % name)
