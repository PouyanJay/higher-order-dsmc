"""The idea of the method: figures/idea.pdf.

    uv run python figure_idea.py

A drawing, with no data in it. Eight particles are eight lines that run
through one step, and a collision ties two of them. The same gas is
treated by Bird's scheme, by Nanbu's and by H-DSMC of the third order.
"""

import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch

import style
from style import BOLD, HAIR, INK, MEDIUM, QUIET, TWO, badge, mixed, plt, save

N = 8
# No pair of a round lies over another, so that each can be seen.
HDSMC = [[(0, 1), (2, 3), (5, 7)], [(1, 2), (3, 5)], [(2, 4), (5, 6)]]
BIRD = [[(0, 1)], [(5, 7)], [(2, 3)], [(1, 2)], [(3, 5)], [(5, 6)], [(2, 4)]]
NANBU = [[(0, 1), (2, 4), (5, 6)]]


def ball(axis, x, y, colour, size=0.21):
    """A small sphere, lit from the upper left."""
    n = 120
    s = np.linspace(-1.0, 1.0, n)
    a, b = np.meshgrid(s, s)
    light = np.clip(1.0 - np.hypot(a + 0.38, b - 0.42) / 1.55, 0.0, 1.0)
    dark, pale = np.array(mixed(colour, INK, 0.30)), np.array(mixed(colour, "#ffffff", 0.62))
    picture = np.ones((n, n, 4))
    picture[..., :3] = dark + (pale - dark) * light[..., None] ** 0.9
    image = axis.imshow(picture, extent=(x - size, x + size, y - size, y + size), origin="lower", zorder=6, interpolation="bicubic")
    image.set_clip_path(Circle((x, y), size, transform=axis.transData))
    axis.add_patch(Circle((x, y), size, facecolor="none", edgecolor="white", linewidth=0.9, zorder=6.1))


def panel(axis, rounds, m, title, lines, spread, tint):
    width = 8.3
    xs = [1.2 + spread * (k + 0.5) for k in range(len(rounds))]
    axis.set_xlim(-0.35, width + 0.35)
    axis.set_ylim(-2.75, N + 1.25)
    axis.set_aspect("equal")
    axis.axis("off")
    met = [0] * N
    for pairs in rounds:
        for pair in pairs:
            for i in pair:
                met[i] += 1
    for i in range(N):
        y = N - 1 - i
        axis.plot([0.35, width], [y, y], color=HAIR, linewidth=1.3, zorder=1, solid_capstyle="round")
        # A particle that is met again in the step is a darker line from
        # its first collision on.
        times = [x for x, pairs in zip(xs, rounds) for pair in pairs if i in pair]
        if len(times) > 1:
            axis.plot([times[0], times[-1]], [y, y], color=m.colour, linewidth=2.0, zorder=2, alpha=0.85)
        ball(axis, 0.28, y, m.colour if met[i] > 1 else mixed(m.colour, "#ffffff", 0.45) if met[i] else "#c3c8d2", 0.30)
    for k, (x, pairs) in enumerate(zip(xs, rounds)):
        if len(rounds) < 5:
            axis.add_patch(FancyBboxPatch((x - 0.62, -0.62), 1.24, N + 0.24, boxstyle="round,pad=0,rounding_size=0.34", facecolor=m.colour, alpha=0.085, edgecolor="none", zorder=0.5))
        for a, b in pairs:
            ya, yb = N - 1 - a, N - 1 - b
            axis.plot([x, x], [ya, yb], color="white", linewidth=5.2, zorder=3, solid_capstyle="round")
            axis.plot([x, x], [ya, yb], color=m.colour, linewidth=2.4, zorder=4, solid_capstyle="round")
            for y in (ya, yb):
                ball(axis, x, y, m.colour, 0.20)
        axis.text(x, -0.98, "%d" % (k + 1), ha="center", va="top", fontsize=6.8, fontfamily=MEDIUM, color=mixed(m.colour, INK, 0.2))
    axis.add_patch(FancyArrowPatch((xs[0] - 0.62, -1.95), (max(xs[-1] + 0.62, xs[0] + 0.62), -1.95), arrowstyle="-|>,head_length=3.2,head_width=1.7", linewidth=1.1, color=INK, zorder=3, shrinkA=0, shrinkB=0))
    axis.text(xs[0] - 0.62, -2.15, lines[1], fontsize=6.9, color=INK, va="top")
    axis.text(0.78, N + 1.13, title, fontsize=8.8, fontfamily=BOLD, color=INK, va="center")
    axis.text(0.78, N + 0.48, lines[0], fontsize=7.1, color=QUIET, va="center")
    badge(axis, 0.28, N + 0.83, m, size=8.6)


def main():
    figure, axes = plt.subplots(1, 3, figsize=(TWO, 0.50 * TWO))
    figure.subplots_adjust(left=0.005, right=0.995, bottom=0.0, top=0.985, wspace=0.03)
    panel(axes[0], BIRD, style.method("bird-batches"), "Bird", ("A particle may collide again", "one after another: seven turns here"), 1.0, None)
    panel(axes[1], NANBU, style.method("nanbu"), "Nanbu", ("At most one collision each", "all at once: one turn"), 1.4, None)
    panel(axes[2], HDSMC, style.method("hdsmc-3"), "H-DSMC", ("It may too, in rounds of separate pairs", "three turns, however many the particles"), 1.75, None)
    save(figure, "idea")


if __name__ == "__main__":
    main()
