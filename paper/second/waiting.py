"""Why rounds must not wait: figures-2/waiting.pdf.

    uv run python second/waiting.py

(a) The energy that two atoms of argon have from each other, as a ground
on which the one runs past the other: a wall about the middle and a moat
around it, with the paths that the solver takes at one energy and many
distances. (b) How many steps the paths of 400 000 colliding pairs take,
counted by the kernel of the flows (gpu/path_lengths.py). (c), (d) Six
rounds of 24 pairs with path lengths as they were drawn, where a round
waits for its longest path, and where a path that is not at its end after
the steps of its round is gone on with beside the next.
"""

import json
import os

import numpy as np

from light import Camera, Scene, show
from look import FULL, GROUND, INK, NAVY, PERI, ROOT, SIZE, SOFT, beside, leader, mixed, plain, plt, save, title, words

from figure_waiting import PAIRS, ROUNDS, path, rounds  # noqa: E402

ORANGE = "#f0692a"
ENERGY = 0.62
TOP, FLAT = 0.40, 0.72  # where the wall is cut off, and how much lower all is drawn


def energy(r):
    i6 = 1.0 / np.maximum(r, 0.5) ** 6
    return 4.0 * (i6 * i6 - i6)


def height(r):
    """The energy, up to where the wall is cut off flat."""
    e = energy(r)
    return FLAT * np.where(e < TOP - 0.12, e, TOP - 0.12 * np.exp(-(np.maximum(e, TOP - 0.12) - TOP + 0.12) / 0.12))


def the_ground(axis, data):
    reach, stride = data["reach"], data["stride"]
    s = Scene()
    # Rings at equal steps of the energy, which is what makes the moat seen.
    n = 1500
    t, r = np.meshgrid(np.linspace(0, 2 * np.pi, 721), np.concatenate([np.linspace(0.02, 0.93, 60), np.linspace(0.935, 1.5, 260), np.linspace(1.51, reach, 160)]))
    across = np.linspace(-reach, reach, n)
    away = np.hypot(*np.meshgrid(across, across))
    e = height(away) / FLAT
    tint = np.ones((n, n, 3)) * np.array(mixed(PERI[1], share=0.0))
    depth = (np.clip(-e, 0, 1) * np.clip((away - 1.0) / 0.10, 0, 1))[..., None]
    tint = tint * (1 - 0.62 * depth) + np.array(mixed(PERI[3], PERI[4], 0.2)) * 0.62 * depth
    steep = np.maximum(np.abs(np.gradient(e, across, axis=0)) + np.abs(np.gradient(e, across, axis=1)), 1e-3)
    for level in np.arange(-0.9, 0.0, 0.15):
        line = np.clip(1.6 - np.abs(e - level) / steep / (2 * reach / n) / 1.15, 0, 1)[..., None]
        line = np.where((away > 1.13)[..., None], line, 0)
        tint = tint * (1 - 0.75 * line) + np.array(mixed(PERI[5], "#ffffff", 0.10)) * 0.75 * line
    skin = s.stuff(0.035, 0.25, picture=tint[::-1])
    x, y = r * np.cos(t), r * np.sin(t)
    s.surface(x, y, height(r), skin, uv=np.stack([0.5 + 0.5 * x / reach, 0.5 + 0.5 * y / reach], axis=-1))
    # The rim of the ground and the side of it that one sees.
    wall, thread = s.stuff(0.03, 0.3), s.stuff(0.0)
    edge = np.linspace(0, 2 * np.pi, 361)
    low = -0.86
    foot = height(np.array(reach))
    q, h = np.meshgrid(edge, np.array([low, foot]))
    s.surface(reach * np.cos(q), reach * np.sin(q), h, wall, PERI[1])
    s.line(np.column_stack([reach * np.cos(edge), reach * np.sin(edge), np.full(361, foot + 0.004)]), 0.011, NAVY, thread)
    s.line(np.column_stack([reach * np.cos(edge), reach * np.sin(edge), np.full(361, low + 0.006)]), 0.009, NAVY, thread)
    blue, hot = s.stuff(0.05, 0.08), s.stuff(0.05, 0.08)

    def run(impact, colour, size, stuff):
        places, _ = path(impact, ENERGY, reach, stride)
        places[:, 1] *= -1
        many = len(places) - 1
        keep = places[:: max(1, len(places) // 700)]
        keep = np.vstack([keep, places[-1]])
        z = height(np.hypot(keep[:, 0], keep[:, 1])) + size * 0.9
        s.line(np.column_stack([keep, z]), size, colour, stuff)
        return keep, z, many

    for impact in (2.35, 2.0, 1.7, 1.3, 0.9, 0.5, 0.15):
        kept = run(impact, PERI[5], 0.022, blue)
        if impact == 2.35:
            grazes = kept
    tried = np.linspace(1.70, 2.30, 2401)
    longest = max(tried, key=lambda b: len(path(b, ENERGY, reach, stride)[0]))
    circles = run(longest, ORANGE, 0.032, hot)
    high = 5.25
    camera = Camera((0.0, 0.0, -0.22), -112, 47, high, (1500, 1100), lens=20)
    see = show(axis, s.drawn(camera, samples=420, level=low, shade=1.0), camera)
    out = see((*circles[0][-1], circles[1][-1]))
    leader(axis, "this one circles:\n%s steps" % format(circles[2], ","), (out[0], out[1]), (0.145, 0.80), mixed(ORANGE, INK, 0.25), line=ORANGE, gap=2, linespacing=1.15)
    out = see((*grazes[0][-1], grazes[1][-1]))
    leader(axis, "this one grazes:\n%d steps" % grazes[2], (out[0], out[1]), (1.235, 0.77), mixed(PERI[5], INK, 0.25), line=PERI[5], gap=2, linespacing=1.15)
    top = see((0.0, 0.0, FLAT * TOP))
    leader(axis, "the other atom", (top[0], top[1]), (1.02, 0.955), gap=2)
    title(axis, "a", "two atoms of argon pass each other", up=2)


def counted(axis, data):
    lengths, counts = np.array(data["counts"]).T
    edges = np.arange(0, 4600, 100)
    share = np.histogram(lengths, bins=edges, weights=counts)[0] / data["pairs"]
    axis.set_yscale("log")
    axis.set_ylim(1e-6, 1.0)
    axis.set_xlim(0, 4600)
    for left, value in zip(edges[:-1], share):
        if value > 0:
            axis.fill_between([left, left + 100], 1e-6, value, facecolor=PERI[3] if left < 2400 else ORANGE, edgecolor=GROUND, linewidth=0.5, zorder=3)
    axis.plot([data["mean"]] * 2, [1e-6, 0.17], color=INK, linewidth=0.9, zorder=4)
    beside(axis, "%d on average" % round(data["mean"]), (data["mean"], 0.17), (7, 3), ha="left", va="center")
    leader(axis, "%s, the longest\nof 400,000 pairs" % format(data["longest"], ","), (data["longest"], 3.2e-6), (3830, 1.5e-4), mixed(ORANGE, INK, 0.25), SIZE - 0.3, line=ORANGE, linespacing=1.15)
    plain(axis, "y", [1e-6, 1e-4, 1e-2, 1.0], ["one in a million", "one in 10,000", "one in 100", "all"])
    plain(axis, "x", [0, 1000, 2000, 3000, 4000], ["0", "1,000", "2,000", "3,000", "4,000"])
    axis.set_xlabel("steps that the path of a pair takes")
    title(axis, "b", "a few paths are very long", up=5)


def lane(axis, row, begins, ends, colour):
    axis.barh(row, max(ends - begins - 6.0, 2.0), left=begins, height=0.70, color=colour, linewidth=0, zorder=3)


def ground(axis, begins, ends, k, rows, top, number=True):
    axis.fill_between([begins, ends - 6.0], -0.75, rows - 0.25, color=GROUND, linewidth=0, zorder=0.5)
    if number:
        words(axis, "round %d" % (k + 1), (0.5 * (begins + ends), top), SOFT, SIZE - 0.7)


def waiting(axis, of_the_rounds):
    now = 0.0
    for k, lengths in enumerate(of_the_rounds):
        longest = max(lengths)
        ground(axis, now, now + longest, k, PAIRS, PAIRS + 1.5)
        for row, length in enumerate(sorted(lengths)):
            lane(axis, row, now, now + length, PERI[3] if length < longest else ORANGE)
        now += longest
    busy = sum(map(sum, of_the_rounds)) / (PAIRS * now)
    return now, busy


def unwaited(axis, of_the_rounds, budget):
    """A round is over after `budget` steps. What is left of a path is
    gone on with by a thread beside the pairs of the next round."""
    now, carried, work, room, k = 0.0, [], 0.0, 0.0, 0
    while k < ROUNDS or carried:
        new = sorted(of_the_rounds[k]) if k < ROUNDS else []
        rows = [(left, True) for left in carried] + [(length, False) for length in new]
        wide = min(budget, max(left for left, _ in rows))
        ground(axis, now, now + wide, k, len(rows), PAIRS + 7.0, k < ROUNDS)
        left_over = []
        for row, (left, old) in enumerate(rows):
            made = min(left, wide)
            lane(axis, row, now, now + made, ORANGE if old else PERI[3])
            work += made
            if left > made:
                left_over.append(left - made)
        room += wide * len(rows)
        now += wide
        carried = left_over
        k += 1
    return now, work / room


def finish(axis, now, upto, top):
    axis.axis("off")
    axis.set_xlim(0, upto)
    axis.set_ylim(-0.9, top)
    axis.plot([now, now], [-0.75, PAIRS], color=INK, linewidth=1.0, zorder=5)
    beside(axis, "done after\n%s steps" % format(int(round(now)), ","), (now, 2.3), (4, 0), linespacing=1.15)


def main():
    with open(os.path.join(ROOT, "results", "gpu", "path-lengths.json")) as f:
        data = json.load(f)
    figure = plt.figure(figsize=(FULL, 0.86 * FULL))
    the_ground(figure.add_axes([0.0, 0.508, 0.53, 0.452]), data)
    counted(figure.add_axes([0.655, 0.575, 0.335, 0.375]), data)
    of_the_rounds = rounds(data, 0)
    upto = 1.135 * sum(max(r) for r in of_the_rounds)
    one, two = figure.add_axes([0.008, 0.268, 0.984, 0.168]), figure.add_axes([0.008, 0.012, 0.984, 0.196])
    a = waiting(one, of_the_rounds)
    b = unwaited(two, of_the_rounds, int(data["straight"]))
    finish(one, a[0], upto, PAIRS + 2.8)
    finish(two, b[0], upto, PAIRS + 8.2)
    title(one, "c", "rounds that wait: the threads work %d%% of the time, and each round waits for the path in orange" % round(100 * a[1]), up=4)
    title(two, "d", "rounds that do not wait: the threads work %d%% of the time, and the rest of a long path, in orange, goes on beside the next round" % round(100 * b[1]), up=4)
    print("waiting: %d steps, %.2f busy; not waiting: %d steps, %.2f busy" % (a + b))
    save(figure, "waiting")


if __name__ == "__main__":
    main()
