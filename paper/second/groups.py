"""The groups of H-DSMC: figures-2/groups.pdf.

    uv run python second/groups.py

(a) The collisions behind a particle of each group; (b) where the
particles of a cell go in the three rounds of a step of the third order;
(c) the share of each group against the length of the step, for five
orders, up to the longest step that each allows. All of it is worked out
from the shares of the method by the code that lays out the rounds
(gpu/layout.py); nothing here is measured.
"""

import os
import sys

import numpy as np
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

from light import Camera, Scene, show
from look import FULL, INK, NAVY, PERI, ROOT, SIZE, SOFT, mixed, plain, plt, save, title, words

sys.path.insert(0, os.path.join(ROOT, "gpu"))
from layout import Layout, shares_of_the_groups  # noqa: E402

STEP = 0.5
GROUPS = ["#ffffff", PERI[2], PERI[3], PERI[4], PERI[5], PERI[6]]
SAID = [INK, INK, INK, "white", "white", "white"]
APART, RISE = 0.74, 1.26


def count(shape):
    return 0 if shape == 0 else 1 + count(shape[0]) + count(shape[1])


def tree(s, marks, shape, left, z, body, tie):
    """A tree of collisions with its last one at the height z; a shape is 0
    for a particle that has not collided, or the pair of its parents."""
    if shape == 0:
        at = (left, 0.0, z)
        marks.append((at, 0))
        s.ball(at, 0.235, GROUPS[0], body)
        return at, left + APART
    one, left = tree(s, marks, shape[0], left, z + RISE, body, tie)
    other, left = tree(s, marks, shape[1], left, z + RISE, body, tie)
    at = (0.5 * (one[0] + other[0]), 0.0, z)
    for parent in (one, other):
        s.bar(at, parent, 0.062, "#f0692a", tie)
    group = count(shape)
    marks.append((at, group))
    s.ball(at, 0.285, GROUPS[group], body)
    return at, left


def trees(axis):
    s = Scene()
    body, tie = s.stuff(0.045, 0.06), s.stuff(0.045, 0.1)
    one = (0, 0)
    two = (one, 0)
    left, feet, marks = 0.0, [], []
    for shape in (0, one, two, (two, 0), (one, one)):
        at, left = tree(s, marks, shape, left, 0.285, body, tie)
        feet.append(at)
        left += 0.36
    right = left - 0.36 - APART
    wide = right + 1.36
    high = wide * 0.545
    camera = Camera((0.5 * right, 0.0, 0.5 * high - 0.90), -90, 11, high, (1760, int(1760 * high / wide)))
    see = show(axis, s.drawn(camera, samples=360, level=0.0, shade=1.0), camera)
    for at, group in marks:
        x, y = see(at)
        words(axis, "%d" % group, (x, y - 0.002), SAID[group], SIZE - 0.2, va="center_baseline")
    for at, text in zip(feet, ("none", "one", "two")):
        x, y = see((at[0], 0, -0.50))
        words(axis, text, (x, y), SOFT)
    x, y = see((0.5 * (feet[3][0] + feet[4][0]), 0, -0.50))
    words(axis, "three collisions, in two ways", (x, y), SOFT)
    title(axis, "a", "a group is a count of collisions", up=1)


def ribbon(axis, x0, a0, b0, x1, a1, b1, colour):
    m = 0.5 * (x0 + x1)
    corners = [(x0, a0), (m, a0), (m, a1), (x1, a1), (x1, b1), (m, b1), (m, b0), (x0, b0), (x0, a0)]
    kinds = [Path.MOVETO] + [Path.CURVE4] * 3 + [Path.LINETO] + [Path.CURVE4] * 3 + [Path.CLOSEPOLY]
    axis.add_patch(PathPatch(Path(corners, kinds), facecolor=colour, edgecolor="none", zorder=1))
    for a, b in ((a0, a1), (b0, b1)):
        axis.add_patch(PathPatch(Path([(x0, a), (m, a), (m, b), (x1, b)], [Path.MOVETO] + [Path.CURVE4] * 3), facecolor="none", edgecolor=NAVY, linewidth=0.45, zorder=3))


def where_they_go(axis, order=3):
    particles = 10**9
    layout = Layout(order, STEP, particles, 1)
    held, moves = [1.0] + [0.0] * order, []
    for kinds in layout.kinds:
        out = [0.0] * (order + 1)
        for low, high, pairs in kinds:
            out[low] += pairs / particles
            out[high] += pairs / particles
        moves.append(out)
    axis.axis("off")
    axis.set_xlim(-0.02, order + 0.78)
    axis.set_ylim(-0.12, 1.02)
    wide, gap = 0.075, 0.028

    def stack(held):
        room, top, edges = 1.0 - gap * order, 1.0, {}
        for g in (g for g in range(order + 1) if held[g] > 1e-12):
            edges[g] = (top - room * held[g], top)
            top -= room * held[g] + gap
        return edges, room

    pale = [mixed(PERI[1], "#ffffff", 0.45), PERI[2], PERI[3], PERI[4]]
    for k in range(order + 1):
        edges, room = stack(held)
        for g, (low, high) in edges.items():
            axis.add_patch(Rectangle((k, low), wide, high - low, facecolor=GROUPS[g], edgecolor=NAVY, linewidth=0.6, zorder=4))
            if k == order:
                words(axis, "group %d" % g, (k + wide + 0.06, 0.5 * (low + high) + (0.028 if g else 0.032)), ha="left")
                words(axis, "%.1f%%" % (100 * held[g]), (k + wide + 0.06, 0.5 * (low + high) - 0.042), SOFT, SIZE - 0.4, ha="left")
        words(axis, "before" if k == 0 else "after round %d" % k, (k + 0.5 * wide, -0.085), SOFT, ha="left" if k == 0 else "center")
        if k == order:
            break
        new = list(held)
        for g, out in enumerate(moves[k]):
            new[g] -= out
            new[k + 1] += out
        after, _ = stack(new)
        into = after[k + 1][1]
        for g, (low, high) in edges.items():
            stays = room * new[g] if g != k + 1 else 0.0
            if g in after and stays > 0:
                ribbon(axis, k + wide, high - stays, high, k + 1, after[g][0], after[g][1], mixed(pale[g], "#ffffff", 0.55))
            goes = room * moves[k][g]
            if goes > 1e-9:
                ribbon(axis, k + wide, low, low + goes, k + 1, into - goes, into, mixed(GROUPS[k + 1], "#ffffff", 0.35))
                into -= goes
        held = new
    title(axis, "b", "where the particles of a cell go in one step", up=5)


def shares(axis, order):
    longest = 1.0 if order == 1 else 2.0 / (order + 1)
    steps = np.linspace(0.0, longest, 240)
    held = np.array([shares_of_the_groups(order, z) for z in steps]).T
    axis.set_xlim(0, 1.0)
    axis.set_ylim(0, 1)
    axis.set_facecolor("none")
    axis.grid(False)
    top = np.ones_like(steps)
    at = int(239 * (1.0 - 0.072 / longest))
    for g in range(order + 1):
        low = top - held[g]
        axis.fill_between(steps, low, top, color=mixed(PERI[1], "#ffffff", 0.45) if g == 0 else GROUPS[g], linewidth=0, zorder=2)
        if g < order:
            axis.plot(steps, low, color=NAVY, linewidth=0.55, zorder=3)
        if held[g, -1] > 0.09:
            words(axis, "%d" % g, (steps[at], 0.5 * (low[at] + top[at])), SAID[g], SIZE - 0.4, va="center_baseline")
        top = low
    axis.plot([0, longest, longest, 0, 0], [0, 0, 1, 1, 0], color=NAVY, linewidth=0.8, zorder=6, clip_on=False, solid_joinstyle="miter")
    if longest < 1:
        axis.plot([longest, 1], [0, 0], color=SOFT, linewidth=0.6, dashes=(1, 2.4), dash_capstyle="round", zorder=1, clip_on=False)
    text = {1: "1", 2: "2/3", 3: "1/2", 4: "2/5", 5: "1/3"}[order]
    plain(axis, "x", [0, longest], ["0", text])
    plain(axis, "y", [0, 0.5, 1.0], ["0", "50%", "100%"] if order == 1 else ["", "", ""])
    axis.annotate("order %d" % order, (0.5 * longest, 1.0), xytext=(0, 4), textcoords="offset points", ha="center", fontsize=SIZE)
    if order == 3:
        axis.set_xlabel("length of the step, $\\zeta$")


def main():
    figure = plt.figure(figsize=(FULL, 0.665 * FULL))
    trees(figure.add_axes([0.0, 0.478, 0.475, 0.475]))
    where_they_go(figure.add_axes([0.525, 0.478, 0.470, 0.468]))
    low = figure.add_gridspec(1, 5, left=0.058, right=0.992, top=0.318, bottom=0.085, wspace=0.14)
    for order in range(1, 6):
        axis = figure.add_subplot(low[order - 1])
        shares(axis, order)
        if order == 3:
            title(axis, "c", "how large each group is at the end of a step, up to the longest step of each order", up=17)
    save(figure, "groups")


if __name__ == "__main__":
    main()
