"""Why rounds must not wait: figures/waiting.pdf.

    uv run python figure_waiting.py

(a) The paths of one atom of argon as the other sees it, at one energy and
many distances; (b) how many steps the paths of 400 000 colliding pairs
take, counted by the kernel of the flows (gpu/path_lengths.py); (c) and
(d) six rounds of 24 pairs with path lengths as they were drawn, where a
round waits for its longest path, and where a path that is not at its end
after the steps of its round is gone on with beside the next.
"""

import json
import math
import os

import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch

import style
from style import BIRD, BOLD, FAINT, HAIR, INK, MEDIUM, NANBU, QUIET, ROOT, SECOND, THIRD, TWO, glow, headline, mixed, plt, said, save

PAIRS, ROUNDS = 24, 6


def path(impact, energy, reach, stride):
    """The path that kernels.h takes, in steps of one length of time."""
    x, y = -math.sqrt(reach * reach - impact * impact), impact
    vx, vy = math.sqrt(2.0 * energy), 0.0
    dt = stride / math.sqrt(2.0 * (energy + 1.0))

    def push(x, y):
        i2 = 1.0 / (x * x + y * y)
        i6 = i2**3
        pull = 24.0 * (2.0 * i6 * i6 - i6) * i2
        return pull * x, pull * y

    ax, ay = push(x, y)
    places = [(x, y)]
    while len(places) < 40000:
        vx, vy = vx + 0.5 * dt * ax, vy + 0.5 * dt * ay
        x, y = x + dt * vx, y + dt * vy
        places.append((x, y))
        if x * x + y * y >= reach * reach:
            break
        ax, ay = push(x, y)
        vx, vy = vx + 0.5 * dt * ax, vy + 0.5 * dt * ay
    return np.array(places), (vx, vy)


def paths(axis, data):
    reach, stride = data["reach"], data["stride"]
    axis.set_aspect("equal")
    axis.set_xlim(-3.15, 3.15)
    axis.set_ylim(-2.95, 2.95)
    axis.axis("off")
    axis.add_patch(Circle((0, 0), reach, facecolor=mixed(THIRD, "#ffffff", 0.955), edgecolor=mixed(THIRD, "#ffffff", 0.6), linewidth=0.9, linestyle=(0, (2.2, 2.2))))
    s = np.linspace(-1, 1, 300)
    a, b = np.meshgrid(s, s)
    light = np.clip(1.0 - np.hypot(a + 0.34, b - 0.38) / 1.5, 0.0, 1.0)
    ball = np.ones((300, 300, 4))
    ball[..., :3] = np.array(mixed(BIRD, "#000000", 0.2)) + (np.array(mixed(BIRD, "#ffffff", 0.75)) - np.array(mixed(BIRD, "#000000", 0.2))) * light[..., None]
    image = axis.imshow(ball, extent=(-0.5, 0.5, -0.5, 0.5), origin="lower", zorder=6, interpolation="bicubic")
    image.set_clip_path(Circle((0, 0), 0.5, transform=axis.transData))
    energy = 0.62
    chosen = [2.35, 2.0, 1.7, 1.3, 0.9, 0.5, 0.15]
    for impact in chosen:
        places, _ = path(impact, energy, reach, stride)
        x, y = places.T
        axis.plot(x, y, color="white", linewidth=3.0, zorder=3)
        axis.plot(x, y, color=mixed(THIRD, "#ffffff", 0.18), linewidth=1.25, zorder=3.2)
    # The distance at which this pair circles the longest.
    tried = np.linspace(1.70, 2.30, 2401)
    longest = max(tried, key=lambda b: len(path(b, energy, reach, stride)[0]))
    places, _ = path(longest, energy, reach, stride)
    x, y = places.T
    glow(axis, x, y, NANBU, width=1.5, zorder=4.4)
    for y in (1.35, 0.95, 0.55):
        axis.annotate("", (-2.72, y), (-3.12, y), arrowprops=dict(arrowstyle="-|>,head_length=0.22,head_width=0.1", linewidth=0.8, color=FAINT, shrinkA=0, shrinkB=0))
    axis.text(2.62, -2.05, "this one takes\n%s steps" % format(len(places) - 1, ","), color=mixed(NANBU, INK, 0.12), fontsize=7.4, fontfamily=MEDIUM, va="center", linespacing=1.35)
    axis.text(2.62, 1.95, "one that grazes\ntakes %d" % (len(path(chosen[0], energy, reach, stride)[0]) - 1), color=mixed(THIRD, INK, 0.2), fontsize=7.4, fontfamily=MEDIUM, va="center", linespacing=1.35)
    headline(axis, "a", "Two atoms of argon", "The path of one as the other sees it")


def counted(axis, data):
    lengths, counts = np.array(data["counts"]).T
    edges = np.arange(0, 4600, 100)
    bars, _ = np.histogram(lengths, bins=edges, weights=counts)
    share = bars / data["pairs"]
    axis.set_yscale("log")
    axis.set_ylim(1e-6, 1.0)
    axis.set_xlim(0, 4600)
    floor = 1e-6
    for left, value in zip(edges[:-1], share):
        if value > 0:
            hot = np.clip((left - 400) / 2200.0, 0.0, 1.0)
            axis.add_patch(FancyBboxPatch((left + 10, floor), 80, value - floor, boxstyle="square,pad=0", facecolor=mixed(THIRD, NANBU, hot), edgecolor="none", zorder=3))
    axis.axvline(data["mean"], color=INK, linewidth=1.1, zorder=4)
    axis.annotate("%d on average" % round(data["mean"]), (data["mean"], 0.62), xytext=(5, 0), textcoords="offset points", fontsize=7.2, fontfamily=MEDIUM, va="center")
    axis.annotate("%s, the longest\nof 400,000 pairs" % format(data["longest"], ","), (data["longest"], 3.4e-6), xytext=(-4, 34), textcoords="offset points", fontsize=7.2, fontfamily=MEDIUM, color=mixed(NANBU, INK, 0.15), ha="right", va="center", arrowprops=dict(arrowstyle="-", color=NANBU, linewidth=0.9, shrinkA=2, shrinkB=2, connectionstyle="arc3,rad=-0.2"))
    axis.set_yticks([1e-6, 1e-4, 1e-2, 1.0])
    axis.set_yticklabels(["1 in a million", "1 in 10,000", "1 in 100", "all"])
    axis.set_xticks([0, 1000, 2000, 3000, 4000])
    axis.set_xticklabels(["0", "1,000", "2,000", "3,000", "4,000"])
    axis.set_xlabel("steps that the path of a pair takes")
    headline(axis, "b", "A few paths are very long", "Share of the colliding pairs, in bins of 100 steps")


def rounds(data, start):
    drawn = data["as_drawn"]
    return [drawn[start + k * PAIRS : start + (k + 1) * PAIRS] for k in range(ROUNDS)]


def lane(axis, row, begins, ends, colour):
    """The time a thread works, as a bar a little thinner than its
    row and a little shorter than its time, to keep the rounds apart."""
    axis.barh(row, max(ends - begins - 7.0, 2.0), left=begins, height=0.74, color=colour, linewidth=0, zorder=3)


def waiting(axis, of_the_rounds, upto):
    now = 0.0
    for k, lengths in enumerate(of_the_rounds):
        longest = max(lengths)
        axis.axvspan(now, now + longest, ymin=0.0, ymax=1.0, facecolor=mixed(THIRD, "#ffffff", 0.93 if k % 2 else 0.965), edgecolor="none", zorder=0.5)
        for row, length in enumerate(lengths):
            lane(axis, row, now, now + length, mixed(THIRD, "#ffffff", 0.12) if length < longest else NANBU)
        axis.text(now + 0.5 * longest, PAIRS + 1.3, "%d" % (k + 1), ha="center", va="center", fontsize=6.8, fontfamily=MEDIUM, color=QUIET)
        now += longest
    busy = sum(map(sum, of_the_rounds)) / (PAIRS * now)
    end(axis, now, upto)
    headline(axis, "c", "Rounds that wait", "The threads work %d%% of the time; in orange the path each round waits for" % round(100 * busy))
    return now, busy


def unwaited(axis, of_the_rounds, budget, upto):
    """A round is over after `budget` steps. What is left of a path is
    gone on with by a thread beside the pairs of the next round."""
    now, carried, work, room = 0.0, [], 0.0, 0.0
    k = 0
    while k < ROUNDS or carried:
        new = of_the_rounds[k] if k < ROUNDS else []
        # The carried pairs take the first rows, and the new ones follow.
        rows = [(left, True) for left in carried] + [(length, False) for length in new]
        wide = min(budget, max(left for left, _ in rows))
        axis.axvspan(now, now + wide, facecolor=mixed(THIRD, "#ffffff", 0.93 if k % 2 else 0.965), edgecolor="none", zorder=0.5)
        left_over = []
        for row, (left, old) in enumerate(rows):
            made = min(left, wide)
            lane(axis, row, now, now + made, NANBU if old else mixed(THIRD, "#ffffff", 0.12))
            work += made
            if left > made:
                left_over.append(left - made)
        room += wide * len(rows)
        if k < ROUNDS:
            axis.text(now + 0.5 * wide, PAIRS + 7.0, "%d" % (k + 1), ha="center", va="center", fontsize=6.8, fontfamily=MEDIUM, color=QUIET)
        now += wide
        carried = left_over
        k += 1
    end(axis, now, upto)
    headline(axis, "d", "Rounds that do not wait", "The threads work %d%% of the time; in orange the rest of a long path, made beside the next round" % round(100 * work / room))
    return now, work / room


def end(axis, now, upto):
    axis.axvline(now, color=INK, linewidth=1.2, zorder=5)
    axis.annotate("done", (now, 0.0), xycoords=("data", "axes fraction"), xytext=(4, 6), textcoords="offset points", fontsize=7.4, fontfamily=BOLD, color=INK)
    axis.set_xlim(0, upto)
    axis.set_yticks([])
    axis.grid(False)
    axis.xaxis.set_major_formatter(lambda v, _: format(int(v), ","))


def main():
    with open(os.path.join(ROOT, "results", "gpu", "path-lengths.json")) as f:
        data = json.load(f)
    figure = plt.figure(figsize=(TWO, 0.80 * TWO))
    top = figure.add_gridspec(1, 2, left=0.02, right=0.985, top=0.925, bottom=0.60, wspace=0.52, width_ratios=[1.0, 1.5])
    low = figure.add_gridspec(2, 1, left=0.02, right=0.985, top=0.470, bottom=0.075, hspace=0.60)
    paths(figure.add_subplot(top[0]), data)
    counted(figure.add_subplot(top[1]), data)
    of_the_rounds = rounds(data, 0)
    whole = sum(max(r) for r in of_the_rounds)
    first, second = figure.add_subplot(low[0]), figure.add_subplot(low[1])
    first.set_ylim(-0.8, PAIRS + 2.4)
    second.set_ylim(-0.8, PAIRS + 8.6)
    first.tick_params(labelbottom=False)
    second.set_xlabel("time, in steps of a path (worked out from measured path lengths, 24 pairs a round)")
    a = waiting(first, of_the_rounds, 1.07 * whole)
    b = unwaited(second, of_the_rounds, int(data["straight"]), 1.07 * whole)
    print("waiting: %d steps, %.2f busy; not waiting: %d steps, %.2f busy" % (a + b))
    save(figure, "waiting")


if __name__ == "__main__":
    main()
