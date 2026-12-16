"""The vortices between two cylinders: figures-2/vortices.pdf.

    uv run python second/vortices.py

A piece of the gap between the two cylinders, cut open. The ring that was
simulated is the lower one; a mirror lies at each of its ends, and the
ring above is the image in one of them. The colour is the gas that
moves out or in, the lines on the cut are the paths of the gas in it, and
the rings are one of these paths drawn all the way round. (a) Above the
critical speed, by Bird's scheme and by the third order; (b) the gas that
moves out in the middle of the gap, of the two; (c) at a speed under the
critical one of the gas and over that of the gas that Nanbu's scheme makes
of it at this step; (d) the strength of the ring along the time at that
speed. Twelve million particles (block V of gpu/second_matrix.py).
"""

import numpy as np
from contourpy import contour_generator

from light import Scene, fitted, show
from look import FULL, INK, NAVY, PERI, SIGNED, SIZE, SOFT, arrow, bar, beside, fine, flat, leader, levels, method, mixed, painted, plain, plt, put, save, title, words

import stored
from figure_vortices import BETWEEN, FAST, along_the_middle, field, of_all, softened, strength

INNER, OUTER, CELLS = 4.0, 5.0, 2
ROUND, DEEP = np.radians(50), 0.5


def upside(found):
    """The ring may turn either way with the same right: it is shown with
    the gas moving out at the head of the cut."""
    return -1 if found["velocity_r"][:10, 56:64].mean() > found["velocity_r"][-10:, 56:64].mean() else 1


def along_the_cut(run):
    found = field(run)
    return softened(found["velocity_z"], 2)[:: upside(found)] * upside(found)


def turned(run):
    """The gas that moves out, in hundredths of the speed of the inner
    cylinder, and what streams out below each height (over its largest),
    which is even on a path of the gas."""
    found = field(run)
    way = upside(found)
    out, density = softened(found["velocity_r"] * 100.0 / run["speed"], 2)[::way], softened(found["density"], 2)[::way]
    r = INNER + (np.arange(run["shells"]) + 0.5) / run["shells"]
    stream = np.cumsum(density * out * r, axis=0)
    stream -= np.linspace(0, 1, len(stream))[:, None] * stream[-1]
    stream = softened(stream, 2)
    return out, np.abs(stream) / np.abs(stream).max()


def drum(axis, run, most, rings, shape, samples=330):
    out, stream = turned(run)
    n = run["along"]
    whole = np.vstack([out, out[::-1]])
    turning = np.vstack([stream, -stream[::-1]])
    fine = 5
    places = [np.linspace(0, s - 1, s * fine) for s in whole.shape]

    def finer(f):
        f = np.apply_along_axis(lambda v: np.interp(places[0], np.arange(len(v)), v), 0, f)
        return np.apply_along_axis(lambda v: np.interp(places[1], np.arange(len(v)), v), 1, f)

    colour, turning_ = finer(whole), finer(turning)
    tint = SIGNED(np.clip(colour / most, -1, 1) * 0.5 + 0.5)[..., :3]
    s = Scene()
    if rings:
        steep = np.hypot(np.gradient(turning_, axis=0), np.gradient(turning_, axis=1)) + 1e-9
        for level in (0.12, 0.3, 0.5, 0.7, 0.87, 0.97):
            cover = np.clip(1.75 - np.abs(np.abs(turning_) - level) / steep, 0, 1)[..., None]
            tint = tint * (1 - 0.9 * cover) + np.array(mixed(NAVY, "#000000", 0.25)) * 0.9 * cover
    face = s.stuff(0.02, 0.3, glow=0.62, picture=tint[::-1], smooth=False)
    body, thread, glass, doughnut = s.stuff(0.035, 0.2), s.stuff(0.0), s.stuff(0.05, 0.02, clear=0.95, shadow=0.08), s.stuff(0.05, 0.07)
    turn = np.linspace(0, ROUND, 121)

    def ring(radius, z):
        return np.column_stack([radius * np.cos(turn), radius * np.sin(turn), np.full_like(turn, z)])

    s.sheet((INNER, 0, 0), (1, 0, 0), (0, 0, CELLS), "#ffffff", face)
    s.sheet((INNER - DEEP, 0, 0), (DEEP, 0, 0), (0, 0, CELLS), mixed(PERI[2], PERI[1], 0.3), body)
    for radius in (INNER - DEEP, INNER):
        a, b = np.meshgrid(turn, (0.0, CELLS))
        s.surface(radius * np.cos(a), radius * np.sin(a), b, body, mixed(PERI[2], PERI[1], 0.3))
    a, b = np.meshgrid(turn, (INNER - DEEP, INNER))
    s.surface(b * np.cos(a), b * np.sin(a), np.full_like(a, CELLS), body, mixed(PERI[2], PERI[1], 0.3))
    a, b = np.meshgrid(turn, (0.0, CELLS))
    s.surface(OUTER * np.cos(a), OUTER * np.sin(a), b, glass, PERI[3])
    for radius in (INNER - DEEP, INNER, OUTER):
        for z in (0.0, CELLS):
            s.line(ring(radius, z), 0.012, NAVY, thread)
        s.bar((radius, 0, 0), (radius, 0, CELLS), 0.012, NAVY, thread)
    for z in (0.0, CELLS):
        s.bar((INNER - DEEP, 0, z), (OUTER, 0, z), 0.012, NAVY, thread)
    s.bar((OUTER * np.cos(ROUND), OUTER * np.sin(ROUND), 0), (OUTER * np.cos(ROUND), OUTER * np.sin(ROUND), CELLS), 0.010, NAVY, thread)
    if rings:
        line = max(contour_generator(z=np.abs(turning[:n])).lines(0.5), key=len)
        line = line[:: max(1, len(line) // 90)]
        line = np.vstack([line, line[:1]])
        for k in range(CELLS):
            z = (line[:, 1] + 0.5) / n
            z = k + (z if k == 0 else 1 - z)
            radius = INNER + (line[:, 0] + 0.5) / run["shells"]
            a, b = np.meshgrid(turn[1:], radius)
            _, c = np.meshgrid(turn[1:], z)
            s.surface(b * np.cos(a), b * np.sin(a), c, doughnut, PERI[3] if k else "#f0692a")
    edge = [(radius * np.cos(t), radius * np.sin(t), z) for radius in (INNER - DEEP, OUTER) for t in np.linspace(0, ROUND, 20) for z in (0, CELLS)]
    camera = fitted(edge, -50, 22, shape, lens=18, room=(0.04, 0.04, 0.035, 0.135))
    see = show(axis, s.drawn(camera, samples=samples, level=0.0, shade=0.9, lamp=(0.55, -0.75, 1.5)), camera)
    return see


def turning(axis, see):
    """The way that the inner cylinder turns."""
    angle = np.radians(np.linspace(11, 37, 40))
    middle = INNER - 0.5 * DEEP
    p = see(np.column_stack([middle * np.cos(angle), middle * np.sin(angle), np.full_like(angle, CELLS)]))
    axis.plot(p[:-3, 0], p[:-3, 1], color=INK, linewidth=0.9, zorder=8)
    arrow(axis, p[-6], p[-1], INK, 0.9, size=6)


def cut(axis, run, most, strength_, rings=True):
    """The cell of the run from the inner cylinder (left) to the outer one:
    the gas that moves out or in, in hundredths of the speed of the inner
    cylinder, its largest values, and the paths of the gas in the cut."""
    out, stream = turned(run)
    n, m = out.shape
    r, z = (np.arange(m) + 0.5) / m, (np.arange(n) + 0.5) / n
    h, v, shown = fine(r, z, out, 4)
    painted(axis, h, v, shown, SIGNED, -most, most)
    flat(axis, equal=True)
    if rings:
        h, v, path = fine(r, z, stream, 3)
        inside = levels(axis, h, v, path, [0.1, 0.3, 0.5, 0.7, 0.88, 0.98], colour=mixed(NAVY, "#ffffff", 0.15), width=0.5)
        for k in (1, 3):
            # An arrow where the path goes up, and one where it goes down.
            line = max(inside.allsegs[k], key=len)
            for side in (np.argmin(line[:, 0]), np.argmax(line[:, 0])):
                a, b = line[side - 2], line[(side + 2) % len(line)]
                i, j = min(int(line[side, 1] * n), n - 1), min(int(line[side, 0] * m), m - 1)
                up = along_the_cut(run)[i, j] > 0
                if (b[1] > a[1]) != up:
                    a, b = b, a
                arrow(axis, line[side] - 0.5 * (b - a), line[side] + 0.5 * (b - a), NAVY, 0.5, size=5)
        for place in (np.unravel_index(np.argmax(out), out.shape), np.unravel_index(np.argmin(out), out.shape)):
            value = out[place]
            high = place[0] > 0.5 * n
            words(axis, ("+%.1f%%" if value > 0 else "−%.1f%%") % abs(value), (r[place[1]], 0.955 if high else 0.045), "white", SIZE - 0.8, rim=SIGNED(0.5 + 0.5 * value / most))
    axis.set_xlim(0, 1)
    axis.set_ylim(0, 1)
    plain(axis, "x", [])
    plain(axis, "y", [])
    for at, text in ((0, "inner"), (1, "outer")):
        axis.annotate(text, (at, 0), xycoords="axes fraction", xytext=(0, -4), textcoords="offset points", ha=("left", "right")[at], va="top", fontsize=SIZE - 0.7)
    for side in ("left", "right"):
        axis.spines[side].set_linewidth(2.2)
        axis.spines[side].set_color(NAVY)
    m = method(run["contestant"])
    axis.annotate(m.name, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 13), textcoords="offset points", ha="center", color=m.word, fontsize=SIZE + 0.2)
    axis.annotate(strength_, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points", ha="center", color=SOFT, fontsize=SIZE - 0.7)


def main():
    every = {}
    for r in sorted(stored.card("vortex-H100-*.json", "vortex-[0-9]-H100-*.json"), key=lambda r: r["seed"]):
        every.setdefault((r["contestant"], r["speed"]), []).append(r)
    runs = {what: some[0] for what, some in every.items()}
    fast = [runs[n, FAST] for n in ("bird-batches", "hdsmc-3")]
    between = [runs[n, BETWEEN] for n in ("bird-batches", "nanbu", "hdsmc-3-2")]
    figure = plt.figure(figsize=(FULL, 0.735 * FULL))
    side, top = 0.205, 0.085
    shape = (1180, 1180)
    axis = put(figure, 0.0, 0.030, 0.270, 0.270)
    see = drum(axis, fast[1], 10.0, True, shape)
    turning(axis, see)
    leader(axis, "inner\ncylinder", see((INNER - 0.5 * DEEP, 0, 0.30)), (0.135, 0.085), size=SIZE - 0.6, linespacing=1.1)
    leader(axis, "outer\ncylinder", see((OUTER, 0, 0.30)), (0.83, 0.085), size=SIZE - 0.6, linespacing=1.1)
    for k, run in enumerate(fast):
        cut(put(figure, 0.275 + 0.232 * k, top, side, side), run, 10.0, "strength " + of_all(every[run["contestant"], FAST]))
    figure.text(0.365, 1.0 - 0.018 / 0.735, "(a) above the critical speed, at 2.3 thermal speeds: the same rings", ha="center", fontsize=SIZE + 0.6)
    bar(figure, 0.425, top + side + 0.040, 0.125, 0.0105, SIGNED, "in 10%", "out 10%")

    axis = put(figure, 0.775, top, 0.215, side)
    axis.axhline(0.0, color=INK, linewidth=0.7, zorder=2)
    bird, third = (method(r["contestant"]) for r in fast)
    x, y = along_the_middle(fast[0])
    axis.plot(x, y, color=bird.colour, linewidth=1.3)
    x, z = along_the_middle(fast[1])
    axis.plot(x[2::6], z[2::6], zorder=5, **third.points(3.6))
    beside(axis, "line: Bird", (0.34, 6.9), (3, 4), bird.word)
    beside(axis, "dots: H-DSMC 3", (0.40, 4.3), (4, 4), third.word)
    axis.set_xlim(0, 1)
    plain(axis, "x", [0, 0.5, 1], ["", "", ""])
    for at, text in ((0, "head"), (1, "foot")):
        axis.annotate(text, (at, 0), xycoords="axes fraction", xytext=(0, -4), textcoords="offset points", ha=("left", "right")[at], va="top", fontsize=SIZE - 0.7)
    plain(axis, "y", [-5, 0, 5, 10], ["−5%", "0", "+5%", "+10%"])
    title(axis, "b", "moving out, mid gap")

    top = 0.470
    for k, run in enumerate(between):
        cut(put(figure, 0.010 + 0.236 * k, top, side, side), run, 6.0, of_all(every[run["contestant"], BETWEEN]), run["found"] > 0.006)
    figure.text(0.348, 1.0 - 0.405 / 0.735, "(c) under the critical speed, at 1.56: Nanbu's ring should not be there", ha="center", fontsize=SIZE + 0.6)
    bar(figure, 0.286, top + side + 0.040, 0.125, 0.0105, SIGNED, "in 6%", "out 6%")

    axis = put(figure, 0.775, top, 0.215, side)
    for run in between:
        m = method(run["contestant"])
        for k, one in enumerate(every[run["contestant"], BETWEEN]):
            x, z = strength(one)
            axis.plot(x, z, color=m.colour if k == 0 else mixed(m.colour, "#ffffff", 0.4), linewidth=1.2 if k == 0 else 0.7, zorder=3 if k == 0 else 2.6)
    beside(axis, "Nanbu", (27, 1.93), (0, -8), method("nanbu").word, ha="center")
    beside(axis, "Bird and H-DSMC 3", (24, 0.07), (0, 9), ha="center")
    axis.set_xlim(0, between[0]["time"] / 1000.0)
    axis.set_ylim(0, 2.3)
    plain(axis, "y", [0, 1, 2], ["0", "1%", "2%"])
    plain(axis, "x", [0, 10, 20, 30, 40])
    axis.set_xlabel("thousands of collision times")
    title(axis, "d", "strength at 1.56")
    save(figure, "vortices")


if __name__ == "__main__":
    main()
