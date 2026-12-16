"""The groups of H-DSMC: figures/groups.pdf.

    uv run python figure_groups.py

(a) The collisions behind a particle of each group; (b) where the
particles of a cell go in the three rounds of a step of the third order;
(c) the share of each group against the length of the step, for five
orders, up to the longest step that each allows. All of it is worked out
from Eq. (22) of the method by the code that lays out the rounds
(gpu/layout.py); nothing here is measured.
"""

import os
import sys

import numpy as np
from matplotlib.patches import Circle, PathPatch, Rectangle
from matplotlib.path import Path

import style
from style import BOLD, FAINT, FIELD, HAIR, INK, MEDIUM, QUIET, ROOT, TWO, badge, headline, method, mixed, plt, save

sys.path.insert(0, os.path.join(ROOT, "gpu"))
from layout import Layout, shares_of_the_groups  # noqa: E402

# A group is how many collisions lie behind a particle: a run of one hue.
GROUPS = ["#dfe3ea"] + [FIELD(at) for at in (0.30, 0.47, 0.64, 0.80, 0.93)]
SAID = [INK, INK, "white", "white", "white", "white"]
STEP = 0.5


def mark(axis, x, y, group, size=0.152, text=True):
    axis.add_patch(Circle((x, y), size, facecolor=GROUPS[group], edgecolor="white", linewidth=1.1, zorder=5))
    if text:
        axis.text(x, y - 0.012, "%d" % group, ha="center", va="center", fontsize=6.9, fontfamily=BOLD, color=SAID[group], zorder=6)


def joined(axis, x0, y0, x1, y1):
    middle = 0.5 * (y0 + y1)
    path = Path([(x0, y0), (x0, middle), (x1, middle), (x1, y1)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    axis.add_patch(PathPatch(path, facecolor="none", edgecolor=HAIR, linewidth=1.3, zorder=2, capstyle="round"))


def count(shape):
    return 0 if shape == 0 else 1 + count(shape[0]) + count(shape[1])


def tree(axis, shape, left, y=0.0, apart=0.345, rise=0.82):
    """Draws a tree of collisions, its last one at the height `y`, with
    the particles that have not collided side by side from `left` on. A
    shape is 0 for such a particle, or the pair of its parents. Returns
    where the last one is and where the next tree may begin."""
    if shape == 0:
        mark(axis, left, y, 0)
        return left, left + apart
    one, left = tree(axis, shape[0], left, y + rise, apart, rise)
    other, left = tree(axis, shape[1], left, y + rise, apart, rise)
    x = 0.5 * (one + other)
    for parent in (one, other):
        joined(axis, x, y, parent, y + rise)
    mark(axis, x, y, count(shape))
    return x, left


def trees(axis):
    axis.set_aspect("equal", anchor="NW")
    axis.axis("off")
    one = (0, 0)
    two = (one, 0)
    left, at = 0.0, []
    for shape in (0, one, two, (two, 0), (one, one)):
        x, left = tree(axis, shape, left)
        at.append(x)
        left += 0.21
    axis.set_xlim(-0.2, left - 0.35)
    axis.set_ylim(-0.60, 2.70)
    for x, text in zip(at, ("none", "1", "2")):
        axis.text(x, -0.40, text, ha="center", va="center", fontsize=7.0, color=QUIET)
    axis.text(0.5 * (at[3] + at[4]), -0.40, "3, in two ways", ha="center", va="center", fontsize=7.0, color=QUIET)
    axis.plot([at[3] - 0.12, at[4] + 0.12], [-0.245, -0.245], color=HAIR, linewidth=0.9, solid_capstyle="round")
    headline(axis, "a", "A group is a count of collisions", "The collisions behind the particle at the foot of each tree")


def ribbon(axis, x0, a0, b0, x1, a1, b1, colour, alpha):
    m = 0.5 * (x0 + x1)
    corners = [(x0, a0), (m, a0), (m, a1), (x1, a1), (x1, b1), (m, b1), (m, b0), (x0, b0), (x0, a0)]
    kinds = [Path.MOVETO] + [Path.CURVE4] * 3 + [Path.LINETO] + [Path.CURVE4] * 3 + [Path.CLOSEPOLY]
    axis.add_patch(PathPatch(Path(corners, kinds), facecolor=colour, edgecolor="none", alpha=alpha, zorder=1))


def where_they_go(axis, order=3):
    particles = 10**9
    layout = Layout(order, STEP, particles, 1)
    held = [1.0] + [0.0] * order
    moves = []
    for kinds in layout.kinds:
        out = [0.0] * (order + 1)
        for low, high, pairs in kinds:
            out[low] += pairs / particles
            out[high] += pairs / particles
        moves.append(out)
    axis.axis("off")
    axis.set_xlim(-0.05, order + 0.92)
    axis.set_ylim(-0.02, 1.12)
    wide, gap = 0.085, 0.022

    def stack(held):
        """The lower and the upper edge of each group, group 0 on top."""
        there = [g for g in range(order + 1) if held[g] > 1e-12]
        room = 1.0 - gap * (order)
        top, edges = 1.0, {}
        for g in there:
            edges[g] = (top - room * held[g], top)
            top -= room * held[g] + gap
        return edges, room

    for k in range(order + 1):
        edges, room = stack(held)
        for g, (low, high) in edges.items():
            axis.add_patch(Rectangle((k, low), wide, high - low, facecolor=GROUPS[g], edgecolor="none", zorder=4))
            if k == order:
                axis.text(k + wide + 0.06, 0.5 * (low + high), "group %d" % g, va="center", fontsize=7.4, fontfamily=MEDIUM, color=INK)
                axis.text(k + wide + 0.50, 0.5 * (low + high), "%.1f%%" % (100 * held[g]), va="center", fontsize=7.2, color=QUIET)
        axis.text(k + 0.5 * wide, 1.055, "before" if k == 0 else "after round %d" % k, ha="center", fontsize=7.2, fontfamily=MEDIUM, color=QUIET)
        if k == order:
            break
        new = list(held)
        for g, out in enumerate(moves[k]):
            new[g] -= out
            new[k + 1] += out
        after, _ = stack(new)
        # What stays in its group, and below it what collides.
        into = after[k + 1][1]
        for g, (low, high) in edges.items():
            stays = room * new[g] if g != k + 1 else 0.0
            if g in after and stays > 0:
                ribbon(axis, k + wide, high - stays, high, k + 1, after[g][0], after[g][1], GROUPS[g], 0.42)
            goes = room * moves[k][g]
            if goes > 1e-9:
                ribbon(axis, k + wide, low, low + goes, k + 1, into - goes, into, GROUPS[k + 1], 0.55)
                into -= goes
        held = new
    headline(axis, "b", "Where the particles of a cell go in one step", "The third order at its longest step, half a mean collision time")


def shares(axis, order, first):
    m = method("nanbu" if order == 1 else "hdsmc-%d" % order)
    longest = 1.0 if order == 1 else 2.0 / (order + 1)
    steps = np.linspace(0.0, longest, 240)
    held = np.array([shares_of_the_groups(order, z) for z in steps]).T
    top = np.ones_like(steps)
    at = int(239 * (1.0 - 0.062 / longest))
    axis.set_xlim(0, 1.0)
    axis.set_ylim(0, 1)
    for g in range(order + 1):
        low = top - held[g]
        axis.fill_between(steps, low, top, color=GROUPS[g], linewidth=0, zorder=2)
        axis.plot(steps, low, color="white", linewidth=0.9, zorder=3)
        if held[g, -1] > 0.06:
            axis.text(longest - 0.062, 0.5 * (low[at] + top[at]), "%d" % g, ha="center", va="center", fontsize=7.4, fontfamily=BOLD, color=SAID[g], zorder=5)
        top = low
    axis.plot([longest, longest], [0, 1], color=INK, linewidth=1.2, zorder=6)
    axis.set_xticks([0, longest] if longest == 1.0 else [0, longest, 1.0])
    axis.set_xticklabels(["0", "1"] if longest == 1.0 else ["0", {2: "2/3", 3: "1/2", 4: "2/5", 5: "1/3"}[order], ""])
    axis.xaxis.get_ticklabels()[1].set_color(INK)
    axis.xaxis.get_ticklabels()[1].set_fontfamily(MEDIUM)
    axis.set_yticks([0, 0.5, 1.0])
    axis.set_yticklabels(["0", "50%", "100%"] if first else [])
    axis.annotate(("First" if order == 1 else {2: "Second", 3: "Third", 4: "Fourth", 5: "Fifth"}[order]) + " order", (0.0, 1.0), xycoords="axes fraction", xytext=(13.5, 6.0), textcoords="offset points", fontsize=7.6, fontfamily=MEDIUM)
    badge(axis, 0.0, 1.0, m, size=6.6, across=(4.5, 8.6), xycoords="axes fraction")
    if order == 3:
        axis.set_xlabel("length of the step, in mean collision times")


def main():
    figure = plt.figure(figsize=(TWO, 0.70 * TWO))
    top = figure.add_gridspec(1, 2, left=0.012, right=0.995, top=0.905, bottom=0.505, wspace=0.08, width_ratios=[1.0, 1.15])
    low = figure.add_gridspec(1, 5, left=0.058, right=0.988, top=0.325, bottom=0.095, wspace=0.16)
    trees(figure.add_subplot(top[0]))
    where_they_go(figure.add_subplot(top[1]))
    for order in range(1, 6):
        axis = figure.add_subplot(low[order - 1])
        shares(axis, order, order == 1)
        if order == 1:
            headline(axis, "c", "How large each group is at the end of a step", "A step can be no longer than where the group one below the last runs out of particles: the black line", left=-26.8, above=19.0)
    save(figure, "groups")


if __name__ == "__main__":
    main()
