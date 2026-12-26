"""The idea of the method: figures-2/idea.pdf.

    uv run python second/idea.py

A drawing, with no data in it. Eight particles lie in one cell. A sheet is
one turn of the machine, the first at the foot, and a bar on it is a
collision. The same gas is treated by Bird's scheme, by Nanbu's and by
H-DSMC of the third order.
"""

import numpy as np

from light import Camera, Scene, show
from look import FULL, INK, PERI, SIZE, SOFT, arrow, plt, save, words

import figure_idea as first_set  # noqa: E402  (found through look)

# Where the particles of the cell are: no bar of a turn lies over another.
AT = np.array([(0.10, 0.45), (0.60, 1.10), (1.24, 1.16), (1.88, 0.98), (1.16, 0.34), (2.34, 0.42), (1.80, 0.00), (2.80, 1.02)])
LOW, HIGH = np.array((-0.36, -0.34)), np.array((3.24, 1.50))
STEP, UNDER = 0.80, 0.145
# The more collisions lie behind a particle, the darker it is.
SHADES = ["#ffffff", PERI[2], PERI[3], PERI[4], PERI[5], PERI[6], PERI[6], PERI[6]]
TURN, RISE = -80, 19
# How much of the scene the eye sees, and how it is lit.
WIDE_SEEN, HIGH_SEEN = 14.6, 7.0
SAMPLES, LEVEL, SHADE = 300, -0.42, 0.95


def stack(s, rounds, move):
    body, sheet, thread, tie = s.stuff(0.045, 0.06), s.stuff(0.03, 0.25, clear=0.60, shadow=0.45), s.stuff(0.0, 0.0, shadow=0.0), s.stuff(0.045, 0.1)
    behind = [0] * 8
    at = np.column_stack([AT + move[:2], np.zeros(8)])
    low, high = LOW + move[:2], HIGH + move[:2]
    for k, pairs in enumerate(rounds):
        z = k * STEP
        s.sheet((*low, z - UNDER), (high[0] - low[0], 0, 0), (0, high[1] - low[1], 0), PERI[2], sheet)
        corners = [(*low, z - UNDER), (high[0], low[1], z - UNDER), (*high, z - UNDER), (low[0], high[1], z - UNDER), (*low, z - UNDER)]
        s.line(corners, 0.0085, PERI[5], thread)
        partner = {i: pair for pair in pairs for i in pair}
        for a, b in pairs:
            behind[a] = behind[b] = behind[a] + behind[b] + 1
            s.bar(at[a] + (0, 0, z), at[b] + (0, 0, z), 0.060, "#f0692a", tie)
        for i in range(8):
            meets = i in partner
            s.ball(at[i] + (0, 0, z - (0.0 if meets else 0.06)), 0.145 if meets else 0.085, SHADES[behind[i]], body)
            if k + 1 < len(rounds):
                s.bar(at[i] + (0, 0, z), at[i] + (0, 0, z + STEP), 0.0065, PERI[4], thread)


def scene():
    """The three stacks, the eye that looks at them, and what stands by
    each: its rounds, its name, the line under it and its turns."""
    s = Scene()
    # The stacks stand side by side as the eye sees them.
    side = np.array([-np.sin(np.radians(TURN)), np.cos(np.radians(TURN)), 0.0])
    schemes = ((first_set.BIRD, "Bird", "a pair waits for the earlier\npairs of its two particles", "seven turns"),
               (first_set.NANBU, "Nanbu", "no particle is in two pairs", "one turn"),
               (first_set.HDSMC, "H-DSMC", "rounds of separate pairs", "three turns"))
    moves = [k * 4.92 * side for k in range(3)]
    for (rounds, *_), move in zip(schemes, moves):
        stack(s, rounds, move)
    camera = Camera(np.array((1.44, 0.58, 2.76)) + 4.70 * side, TURN, RISE, HIGH_SEEN, (3000, int(3000 * HIGH_SEEN / WIDE_SEEN)))
    return s, camera, schemes, moves


def written(axis, see, schemes, moves, ink=INK, soft=SOFT):
    """The names, the lines under them and the turns, as type."""
    for (rounds, name, under, turns), move in zip(schemes, moves):
        low, over = LOW + move[:2], HIGH + move[:2]
        last = (len(rounds) - 1) * STEP
        top = see((low[0], over[1], last))[1]
        middle = 0.5 * (see((*low, 0))[0] + see((*over, 0))[0])
        lines = 1 + under.count("\n")
        words(axis, name, (middle, top + 0.058 + 0.041 * lines), ink, size=SIZE + 2.4)
        words(axis, under, (middle, top + 0.034 + 0.0185 * (lines - 1)), soft, SIZE - 0.2, linespacing=1.15)
        left, foot, head = see((*low, 0))[0] - 0.035, see((*low, -UNDER))[1], see((*low, last))[1]
        if len(rounds) > 1:
            arrow(axis, (left, foot), (left, head + 0.05), ink, 0.8, size=6.5)
            words(axis, turns, (left - 0.024, 0.5 * (foot + head + 0.05)), ink, rotation=90)
        else:
            words(axis, turns, (left - 0.010, foot + 0.055), ink, rotation=90)


def main():
    s, camera, schemes, moves = scene()
    figure = plt.figure(figsize=(FULL, FULL * HIGH_SEEN / WIDE_SEEN))
    axis = figure.add_axes([0, 0, 1, 1])
    see = show(axis, s.drawn(camera, samples=SAMPLES, level=LEVEL, shade=SHADE), camera)
    written(axis, see, schemes, moves)
    save(figure, "idea")


if __name__ == "__main__":
    main()
