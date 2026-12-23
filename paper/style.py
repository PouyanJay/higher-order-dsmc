"""The look that all the figures of the paper share.

Every method has one colour and one badge, the same in every figure: the
badge is the order of the method, so that nobody needs the colours to
tell the curves apart, and a B for Bird's scheme. A curve carries its
badge at its end, and no figure needs a box of lines to be looked up.
The sizes are those of a journal page: one column is 90 mm, two are 190.
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import PathPatch, Polygon
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "figures")
MM = 1.0 / 25.4
ONE, TWO = 90.0 * MM, 190.0 * MM

INK, QUIET, HAIR, FAINT = "#12151c", "#6b7280", "#c9ced8", "#eceef3"
BIRD, CELLS, NANBU, SECOND, THIRD = "#1d2230", "#98a0b0", "#f2622e", "#0d9f8c", "#2f5fe8"
FOURTH, FIFTH = "#8b46d9", "#c93a86"

TEXT = ["Avenir Next", "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"]
MEDIUM = ["Avenir Next Medium"] + TEXT
BOLD = ["Avenir Next Demi Bold"] + TEXT


def _map(name, *colours):
    return LinearSegmentedColormap.from_list(name, colours, N=1024)


# For a picture of a field: from the paper to the night through one run of
# hues whose lightness falls all the way; and for a field with a sign two
# hues that meet in the colour of the paper.
FIELD = _map("field", "#ffffff", "#e3ecff", "#a9c4ff", "#5f8df5", "#3a56d6", "#37309c", "#241653", "#120a26")
HEAT = _map("heat", "#ffffff", "#fff0dc", "#ffd19a", "#ff9c5b", "#ee5a3c", "#b92457", "#6a1459", "#260a33")
SIGNED = _map("signed", "#14245c", "#2f5fe8", "#93b1f7", "#f7f7f9", "#f9b295", "#ee5528", "#6d1a12")


def mixed(colour, other="#ffffff", share=0.5):
    """The colour with so much of another in it."""
    a, b = np.array(to_rgb(colour)), np.array(to_rgb(other))
    return tuple(a * (1.0 - share) + b * share)


class Method:
    def __init__(self, name, short, badge, colour, marker="o", hollow=False):
        self.name, self.short, self.badge, self.colour, self.marker, self.hollow = name, short, badge, colour, marker, hollow

    def points(self, size=4.6):
        return dict(
            color=self.colour, marker=self.marker, markersize=size, markeredgewidth=1.1 if self.hollow else 0.8,
            markerfacecolor="white" if self.hollow else self.colour, markeredgecolor=self.colour if self.hollow else "white",
        )


METHODS = {
    "bird-batches": Method("Bird, in batches", "Bird", "B", BIRD, "s"),
    "bird-cells": Method("Bird, one thread to a cell", "Bird, a thread to a cell", "B", CELLS, "s", hollow=True),
    "nanbu": Method("Nanbu, first order", "Nanbu", "1", NANBU, "^"),
    "hdsmc-2": Method("H-DSMC, second order", "H-DSMC 2", "2", SECOND, "v"),
    "hdsmc-3": Method("H-DSMC, third order", "H-DSMC 3", "3", THIRD, "o"),
    "hdsmc-4": Method("H-DSMC, fourth order", "H-DSMC 4", "4", FOURTH, "D"),
    "hdsmc-5": Method("H-DSMC, fifth order", "H-DSMC 5", "5", FIFTH, "p"),
    # The orders 2 and 3 made of Nanbu's steps: the hue of the order, with
    # a badge that is not filled.
    "stages-2": Method("Runge-Kutta stages, second order", "Runge-Kutta 2", "2", "#3fbfae", "v", hollow=True),
    "stages-3": Method("Runge-Kutta stages, third order", "Runge-Kutta 3", "3", "#7a9cf5", "o", hollow=True),
}


def method(name):
    """The method of a contestant, whatever parts its step is made in."""
    if name in METHODS:
        return METHODS[name]
    words = name.split("-")
    return METHODS["nanbu" if words[0] == "nanbu" else "-".join(words[:2])]


plt.rcParams.update({
    "font.family": TEXT, "font.size": 7.6, "axes.labelsize": 7.6, "xtick.labelsize": 7.0, "ytick.labelsize": 7.0,
    "mathtext.fontset": "custom", "mathtext.rm": "Avenir Next", "mathtext.it": "Avenir Next:italic",
    "mathtext.bf": "Avenir Next Demi Bold", "mathtext.fallback": "stixsans",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": HAIR, "axes.linewidth": 0.8, "axes.labelpad": 5.0,
    "xtick.color": HAIR, "ytick.color": HAIR, "xtick.labelcolor": QUIET, "ytick.labelcolor": QUIET,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3.0, "ytick.major.size": 0.0,
    "xtick.minor.size": 0.0, "ytick.minor.size": 0.0, "xtick.major.width": 0.8, "xtick.major.pad": 3.5, "ytick.major.pad": 5.0,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.grid": True, "axes.grid.axis": "y", "grid.color": FAINT, "grid.linewidth": 0.8, "axes.axisbelow": True,
    "legend.frameon": False, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
    "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 600, "image.interpolation": "bicubic",
})


def headline(axes, letter, title, under=None, left=0.0, above=0.0):
    """The letter of a panel, what it shows, and under that what it says."""
    down = 13.0 if under else 2.0
    put = dict(xycoords="axes fraction", textcoords="offset points", va="baseline", annotation_clip=False)
    axes.annotate(letter, (0.0, 1.0), xytext=(left, 8.0 + down + above), fontfamily=BOLD, fontsize=10.0, color=INK, **put)
    axes.annotate(title, (0.0, 1.0), xytext=(left + 12.5, 8.0 + down + above), fontfamily=BOLD, fontsize=8.6, color=INK, **put)
    if under:
        axes.annotate(under, (0.0, 1.0), xytext=(left + 12.5, 9.5 + above), fontsize=7.2, color=QUIET, **put)


def badge(axes, x, y, m, size=7.2, across=(0.0, 0.0), name=None, side="right", colour=INK, **more):
    """The badge of a method at a place, and its name beside it."""
    coords = more.pop("xycoords", "data")
    fill = "white" if m.hollow else m.colour
    axes.annotate(
        m.badge, (x, y), xycoords=coords, xytext=across, textcoords="offset points", ha="center", va="center_baseline",
        fontfamily=BOLD, fontsize=size - 0.4, color=m.colour if m.hollow else "white", zorder=9, annotation_clip=False,
        bbox=dict(boxstyle="circle,pad=0.28", facecolor=fill, edgecolor=m.colour if m.hollow else "white", linewidth=1.0),
    )
    if name:
        away = size * 1.15 if side == "right" else -size * 1.15
        axes.annotate(
            name, (x, y), xycoords=coords, xytext=(across[0] + away, across[1]), textcoords="offset points",
            ha="left" if side == "right" else "right", va="center_baseline", fontsize=7.2, fontfamily=MEDIUM, color=colour,
            zorder=9, annotation_clip=False, path_effects=[effects.withStroke(linewidth=2.4, foreground="white")],
        )


def ends(axis, values, at, away=15.0):
    """The badges of the curves at their ends, moved apart where they
    would lie on each other."""
    places = sorted((axis.transData.transform((at, v))[1] * 72.0 / axis.figure.dpi, name) for name, v in values.items())
    low, high = [v * 72.0 / axis.figure.dpi for v in axis.get_window_extent().intervaly]
    room, put = 10.6, [p[0] for p in places]
    for _ in range(400):
        for i in range(len(put) - 1):
            lack = room - (put[i + 1] - put[i])
            if lack > 0:
                put[i] -= 0.5 * lack
                put[i + 1] += 0.5 * lack
        put[0] = max(put[0], low + 4.0)
    for place, (was, name) in zip(put, places):
        badge(axis, at, values[name], method(name), size=6.4, across=(away, place - was))


def glow(axes, x, y, colour, width=1.7, zorder=3, strength=1.0, **more):
    """A curve with a soft light of its own colour about it."""
    for wide, clear in ((k * 1.0, 0.030) for k in range(1, 10)):
        axes.plot(x, y, color=colour, linewidth=width + wide, alpha=clear * strength, zorder=zorder - 0.5, solid_capstyle="butt", **more)
    return axes.plot(x, y, color=colour, linewidth=width, zorder=zorder, **more)


def wash(axes, outline, colour, start=0.34, end=0.0, along="y", zorder=1.0):
    """The area in the outline (points of the data), filled with the
    colour from `start` of it to `end` of it, along an axis: from its top
    down, or from its right to its left."""
    outline = np.asarray(outline, dtype=float)
    limits = axes.get_xlim(), axes.get_ylim()
    patch = Polygon(outline, closed=True, facecolor="none", edgecolor="none", transform=axes.transData)
    axes.add_patch(patch)
    inside = axes.transAxes.inverted().transform(axes.transData.transform(outline))
    low, high = inside.min(axis=0), inside.max(axis=0)
    n = 256
    ramp = np.linspace(end, start, n)
    picture = np.ones((n, n, 4))
    picture[..., :3] = to_rgb(colour)
    picture[..., 3] = ramp[:, None] if along == "y" else ramp[None, :]
    image = axes.imshow(
        picture, extent=(low[0], high[0], low[1], high[1]), transform=axes.transAxes, origin="lower", aspect="auto",
        zorder=zorder, interpolation="bilinear",
    )
    image.set_clip_path(patch)
    axes.set_xlim(limits[0])
    axes.set_ylim(limits[1])


def fall(axes, x, y, colour, depth=0.30, start=0.30, up=False, zorder=1.0, upto=None):
    """The light that a curve throws under it (or over it): the colour,
    strongest at the curve and gone at `depth` of the panel from it, or
    at the level `upto` of the data where that is nearer."""
    limits = axes.get_xlim(), axes.get_ylim()
    turn = axes.transAxes.inverted().transform
    at = turn(axes.transData.transform(np.column_stack([np.asarray(x, float), np.asarray(y, float)])))
    n = 700
    across = np.linspace(at[:, 0].min(), at[:, 0].max(), n)
    order = np.argsort(at[:, 0])
    height = np.interp(across, at[order, 0], at[order, 1])
    down = np.linspace(0.0, 1.0, n)[:, None]
    away = (down - height[None, :]) if up else (height[None, :] - down)
    reach = np.full(n, depth)
    if upto is not None:
        level = turn(axes.transData.transform([(limits[0][0], upto)]))[0, 1]
        reach = np.maximum(np.abs(height - level), 1e-6)
    clear = np.where((away >= 0.0) & (away <= reach), np.clip(1.0 - away / reach, 0.0, 1.0) ** 1.35, 0.0) * start
    picture = np.empty((n, n, 4))
    picture[..., :3] = to_rgb(colour)
    picture[..., 3] = clear
    axes.imshow(picture, extent=(across[0], across[-1], 0.0, 1.0), transform=axes.transAxes, origin="lower", aspect="auto", zorder=zorder, interpolation="bilinear")
    axes.set_xlim(limits[0])
    axes.set_ylim(limits[1])


def said(axes, text, at, colour=QUIET, size=7.0, bold=False, **more):
    """A word on the picture, on a thin ground of the paper's colour."""
    more.setdefault("ha", "center")
    more.setdefault("va", "center")
    return axes.text(
        at[0], at[1], text, fontsize=size, color=colour, fontfamily=BOLD if bold else TEXT, zorder=8,
        path_effects=[effects.withStroke(linewidth=2.6, foreground="white")], **more)


def save(figure, name):
    os.makedirs(OUT, exist_ok=True)
    figure.savefig(os.path.join(OUT, name + ".pdf"))
    figure.savefig(os.path.join(OUT, name + ".png"), dpi=300)
    plt.close(figure)
    print("figures/%s.pdf" % name)
