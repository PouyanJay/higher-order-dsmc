"""The field of the vortices between two cylinders: figures/vortices.pdf.

    uv run python figure_vortices.py

Cuts through the gap along the axis, with the inner cylinder at the foot
and the outer one at the head, and a mirror at each end. (a) The ring at
a speed above the critical one, by Bird's scheme and by the third order,
and (b) the gas that moves out in the middle of the gap, of the two; (c)
the same cut at a speed that lies under the critical speed of the gas and
above that of the gas that Nanbu's scheme makes of it at this step; (d)
the strength of the ring along the time at that speed, every one of the
gases that were made, each from a start of its own. Twelve million particles
in one copy of the flow (block V of gpu/second_matrix.py). The pictures are
of the first gas; the strengths are the mean of them all, with its error.
"""

import numpy as np

import stored
import style
from style import HAIR, INK, MEDIUM, QUIET, SIGNED, TWO, badge, glow, headline, method, mixed, plt, save

FAST, BETWEEN = 2.3, 1.56


def field(run):
    """The columns of the field at the end, as (along the axis, across)."""
    shape = (run["along"], run["shells"])
    return {name: np.array(values).reshape(shape) for name, values in zip(run["columns"], run["in_the_end"])}


def softened(values, times=1):
    """The field with each place joined with its neighbours."""
    for _ in range(times):
        p = np.pad(values, 1, mode="edge")
        values = (4 * p[1:-1, 1:-1] + 2 * (p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:]) + p[:-2, :-2] + p[:-2, 2:] + p[2:, :-2] + p[2:, 2:]) / 16.0
    return values


def cut(axis, run, most, under, lines):
    """The velocity towards the outer cylinder as the colour, in hundredths
    of the speed of the inner one, and the paths that the gas moves on in
    the cut; where it hardly moves there are none."""
    found = field(run)
    by = 100.0 / run["speed"]
    out, along = softened(found["velocity_r"] * by, 2), softened(found["velocity_z"] * by, 2)
    long, high = run["height"], run["gap"]
    image = axis.imshow(out.T, extent=(0, long, 0, high), origin="lower", cmap=SIGNED, vmin=-most, vmax=most, aspect="equal", interpolation="bicubic")
    z, r = (np.arange(run["along"]) + 0.5) * long / run["along"], (np.arange(run["shells"]) + 0.5) * high / run["shells"]
    if lines:
        pace = np.hypot(out, along)
        axis.streamplot(z, r, along.T, out.T, color=mixed(INK, "#ffffff", 0.12), linewidth=0.35 + 0.75 * np.clip(pace.T / most, 0, 1), density=0.85, arrowsize=0.55, minlength=0.25, zorder=3)
    axis.set_xlim(0, long)
    axis.set_ylim(0, high)
    axis.grid(False)
    axis.set_xticks([])
    axis.set_yticks([])
    for side in ("top", "bottom"):
        axis.spines[side].set_visible(True)
        axis.spines[side].set_color(INK if side == "bottom" else QUIET)
        axis.spines[side].set_linewidth(2.2 if side == "bottom" else 1.2)
    m = method(run["contestant"])
    badge(axis, 0.0, 1.0, m, size=6.6, across=(5.5, 9.0), xycoords="axes fraction", name=m.short, colour=mixed(m.colour, INK, 0.2))
    if under:
        axis.annotate(under, (1.0, 1.0), xycoords="axes fraction", xytext=(0, 5.6), textcoords="offset points", ha="right", fontsize=7.0 if under.startswith("strength") else 6.1, color=QUIET)
    return image


def scale(figure, image, axis, most):
    place = axis.inset_axes([1.05, 0.0, 0.045, 1.0])
    bar = figure.colorbar(image, cax=place)
    bar.outline.set_visible(False)
    bar.set_ticks([-most, 0, most])
    bar.ax.set_yticklabels(["in %g%%" % most, "0", "out %g%%" % most])
    bar.ax.tick_params(length=0, pad=3)


def strength(run):
    """The strength of the strongest ring by time, in hundredths of the
    speed of the cylinder."""
    course = 100.0 * np.abs(np.array(run["course"]))[:, run["ring"] - 1] / run["speed"]
    return (np.arange(len(course)) + 1) * run["stretch"] / 1000.0, course


def along_the_middle(run):
    """The gas that moves out, in the middle of the gap, along the axis. A
    ring may turn either way with the same right; here it is turned so that
    the gas moves out at the start."""
    out = field(run)["velocity_r"] * 100.0 / run["speed"]
    half = run["shells"] // 2
    line = out[:, half - 4 : half + 4].mean(axis=1)
    return (np.arange(run["along"]) + 0.5) / run["along"], line if line[:10].mean() > 0 else line[::-1]


def of_all(some):
    """The strength of the ring at the end in all the gases of a method,
    with the error of its mean, in hundredths of the cylinder's speed."""
    mean, error = stored.mean_and_error([100.0 * r["found"] for r in some])
    if len(some) < 2:
        return "%.2f%%" % mean
    # As many digits as the first of the error.
    digits = max(0, -int(np.floor(np.log10(error))))
    return "%.*f ± %.*f%%" % (digits, mean, digits, error)


def squares(figure, many, left, top, side, apart):
    wide, high = figure.get_size_inches()
    return [figure.add_axes([left + k * (side + apart), top - side * wide / high, side, side * wide / high]) for k in range(many)]


def main():
    every = {}
    for r in sorted(stored.card("vortex-H100-*.json", "vortex-[0-9]-H100-*.json"), key=lambda r: r["seed"]):
        every.setdefault((r["contestant"], r["speed"]), []).append(r)
    runs = {what: some[0] for what, some in every.items()}
    fast = [runs[n, FAST] for n in ("bird-batches", "hdsmc-3")]
    between = [runs[n, BETWEEN] for n in ("bird-batches", "nanbu", "hdsmc-3-2")]
    figure = plt.figure(figsize=(TWO, 0.80 * TWO))
    most = 10.0
    places = squares(figure, 2, 0.022, 0.880, 0.255, 0.028)
    for axis, run in zip(places, fast):
        image = cut(axis, run, most, "strength " + of_all(every[run["contestant"], FAST]), True)
    headline(places[0], "a", "Above the critical speed: the same ring", "Cut through the gap; the inner cylinder, at the foot, at 2.3 thermal speeds", above=17.0)
    scale(figure, image, axis, most)

    axis = figure.add_axes([0.715, 0.561, 0.270, 0.319])
    axis.axhline(0.0, color=INK, linewidth=1.0, zorder=2)
    x, y = along_the_middle(fast[0])
    bird, third = (method(r["contestant"]) for r in fast)
    glow(axis, x, y, bird.colour, width=2.6, strength=0.6)
    x, z = along_the_middle(fast[1])
    axis.plot(x[2::6], z[2::6], linestyle="none", zorder=5, **third.points(4.2))
    print("in the middle of the gap: apart by %.2f at most, %.2f in the mean, of a highest of %.2f" % (np.abs(y - z).max(), np.sqrt(np.mean((y - z) ** 2)), np.abs(y).max()))
    badge(axis, 0.40, 8.2, bird, size=6.6, name="Bird", colour=mixed(bird.colour, INK, 0.2))
    badge(axis, 0.40, 6.6, third, size=6.6, name="H-DSMC 3", colour=mixed(third.colour, INK, 0.2))
    axis.set_xlim(0, 1)
    axis.set_xticks([0, 0.5, 1])
    axis.set_xticklabels(["one end", "along the axis", "other end"])
    for label, side in zip(axis.get_xticklabels(), ("left", "center", "right")):
        label.set_ha(side)
    axis.yaxis.set_major_formatter(lambda v, _: "%+g%%" % v if v else "0")
    headline(axis, "b", "Laid over each other", "Gas moving out, mid gap; one mirrored", left=-26.0, above=17.0)

    small = 6.0
    places = squares(figure, 3, 0.022, 0.345, 0.168, 0.0195)
    for axis, run in zip(places, between):
        image = cut(axis, run, small, of_all(every[run["contestant"], BETWEEN]), run["found"] > 0.006)
    headline(places[0], "c", "Nanbu's scheme makes a ring that should not be there", "At 1.56: under the critical speed of the gas, 1.63, over that of Nanbu's gas, 1.48", above=17.0)
    scale(figure, image, axis, small)

    axis = figure.add_axes([0.715, 0.095, 0.245, 0.250])
    for run in between:
        m = method(run["contestant"])
        for k, one in enumerate(every[run["contestant"], BETWEEN]):
            x, z = strength(one)
            if k == 0:
                y = z
                glow(axis, x, y, m.colour, width=1.5, strength=1.0 if m.badge == "1" else 0.5)
            else:
                axis.plot(x, z, color=mixed(m.colour, "#ffffff", 0.35), linewidth=0.9, zorder=2.6)
        badge(axis, x[-1], y[-1], m, size=6.2, across=(8, {"B": 1.5, "1": 0.0, "3": 14.5}[m.badge]))
    axis.set_xlim(0, between[0]["time"] / 1000.0)
    axis.set_ylim(0, 2.2)
    axis.set_yticks([0, 1, 2])
    axis.set_xlabel("thousands of mean collision times")
    axis.yaxis.set_major_formatter(lambda v, _: "%g%%" % v)
    headline(axis, "d", "It grows out of the noise", "Strength of the ring at 1.56", left=-26.0, above=17.0)
    for what, some in every.items():
        print(what, of_all(some), ["%.3f" % (100 * r["found"]) for r in some])
    save(figure, "vortices")


if __name__ == "__main__":
    main()
