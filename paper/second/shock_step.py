"""What the step does to a shock wave: figures-2/shock-step.pdf.

    uv run python second/shock_step.py

How far the thickness of the wave is off that of Bird's scheme at its
shortest step, against the step, at Mach 8 and Mach 3.38 in variable hard
spheres (block W1); and the same at one step against the Mach number, in
two gases (block W2).
"""

import math

import numpy as np

from look import FULL, INK, SIZE, SOFT, method, names, plain, plt, put, save, title, words

import shock_data
from figure_shock_step import FOUR, off


def panel(axis, lines, letter, title_, shift):
    axis.axhline(0.0, color=INK, linewidth=0.7, zorder=1.2)
    for k, name in enumerate(FOUR):
        rows, m = np.array(lines[name]), method(name)
        axis.plot(rows[:, 0], rows[:, 1], color=m.colour, zorder=2 + 0.3 * k)
        axis.errorbar(rows[:, 0] * (1.0 + shift * (k - 1.5)), rows[:, 1], yerr=rows[:, 2], elinewidth=0.8, zorder=5 + k, **m.points(4.0))
    title(axis, letter, title_)


def main():
    every = shock_data.waves("shock-H100-*.json")
    figure = plt.figure(figsize=(FULL, 0.385 * FULL))
    axes = [put(figure, 0.052 + 0.322 * k, 0.034, 0.294, 0.285) for k in range(3)]
    for axis, mach, letter in ((axes[0], 8.0, "a"), (axes[1], 3.38, "b")):
        best = every[("vhs-argon", "bird-batches", mach, 0.1)]
        axis.set_xscale("log")
        lines = {n: [(z,) + off(every[("vhs-argon", n, mach, z)], best) for z in (0.4, 0.8, 1.6)] for n in FOUR}
        panel(axis, lines, letter, "Mach %g" % mach, 0.016)
        axis.set_xlim(0.35, 1.83)
        plain(axis, "x", [0.4, 0.8, 1.6])
        axis.set_xlabel("collision fraction of the step")
    for axis in axes[:2]:
        words(axis, "here Nanbu's\nis in two parts", (1.30, -8.1), SOFT, SIZE - 0.8, linespacing=1.15)
    axis = axes[2]
    lines = {n: [] for n in FOUR}
    for mach in sorted({k[2] for k in every}):
        for n in FOUR:
            pairs = [off(every[(g, n, mach, 0.8)], every[(g, "bird-batches", mach, 0.8)]) for g in ("vhs-argon", "vhs-0.72")]
            lines[n].append((mach, 0.0, 0.0) if n == "bird-batches" else (mach, sum(p[0] for p in pairs) / 2.0, math.hypot(pairs[0][1], pairs[1][1]) / 2.0))
    panel(axis, lines, "c", "every Mach number, step of 0.8", 0.0)
    axis.set_xlim(1.0, 9.5)
    plain(axis, "x", range(1, 10))
    axis.set_xlabel("Mach number")
    for k, axis in enumerate(axes):
        axis.set_ylim(-9.6, 2.5)
        plain(axis, "y", [-8, -6, -4, -2, 0, 2], ["−8%", "−6%", "−4%", "−2%", "0", "+2%"] if k == 0 else [""] * 6)
    names(axes[2], ("bird-batches", "hdsmc-2", "hdsmc-3", "nanbu"), (0.62, 0.665), gap=9.8)
    save(figure, "shock-step")


if __name__ == "__main__":
    main()
