"""Inside the shock wave at Mach 8: figures/shock-inside.pdf.

    uv run python figure_shock_inside.py

(a) How the atoms are spread over the velocities along the flow, place by
place through the wave, in a hundred million argon atoms whose collisions
are followed along their path by argon's own force, by H-DSMC of the third order: the cold
stream comes in from the left as a thin line and the hot gas goes out on
the right, and between them both are there at once. Above it the density
and the temperatures. (b) The wave leaving the mirror: the density by the
place and the time. (c) and (d) What the step of Nanbu's scheme and that
of H-DSMC change in the picture (a), in variable hard spheres at the step
of 0.8 collisions behind the wave, against Bird's scheme.
"""

import numpy as np
from matplotlib.ticker import FixedLocator, NullLocator

import shock_data
import style
from style import BOLD, FIELD, HEAT, INK, QUIET, SIGNED, TWO, glow, headline, mixed, plt, save

PLACES = (-9.0, 5.0)


def softened(picture, rows=1.0, columns=1.0):
    for axis, wide in ((0, rows), (1, columns)):
        if wide > 0:
            at = np.arange(-int(3 * wide) - 1, int(3 * wide) + 2)
            weights = np.exp(-0.5 * (at / wide) ** 2)
            weights /= weights.sum()
            picture = np.apply_along_axis(lambda v: np.convolve(np.pad(v, len(at) // 2, mode="edge"), weights, mode="valid"), axis, picture)
    return picture


def velocities(run):
    """The places, the velocities along the flow in the frame of the wave
    and the share of the atoms at each, over the density ahead of it."""
    v = run["velocities"]
    counts = np.array(v["along"], float)
    places = (np.arange(v["columns"]) + 0.5) / v["columns"] * 2.0 * v["half"] - v["half"]
    along = run["speed_of_the_wave"] - (v["lowest"] + (np.arange(v["bins"]) + 0.5) * v["step"])
    counts = counts[::-1, ::-1]
    cold = counts[: v["columns"] // 12].sum(axis=1).mean()
    return places, along[::-1], counts / cold / v["step"]


def picture_of(runs, name, gas):
    run = next(r for (g, n, _, _), some in runs.items() if g == gas and n == name for r in some)
    return run, velocities(run)


def the_velocities(axis, top, runs):
    run, (x, u, f) = picture_of(runs, "hdsmc-3", "argon")
    axis.set_xlim(*PLACES)
    axis.set_ylim(-10.0, u[-1])
    shown = np.clip(softened(f, 0.6, 0.6), 1e-5, None)
    level = np.log10(shown)
    image = axis.imshow(level.T, extent=(x[0] - 0.5 * (x[1] - x[0]), x[-1] + 0.5 * (x[1] - x[0]), u[0], u[-1]), origin="lower", aspect="auto", cmap=HEAT,
                        vmin=-3.6, vmax=0.0, interpolation="bicubic", zorder=1)
    axis.contour(x, u, softened(level, 1.0, 1.0).T, levels=[-3.0, -2.5, -2.0, -1.5, -1.0, -0.5], colors=[(1, 1, 1, 0.55)], linewidths=0.55, linestyles="solid", zorder=2)
    axis.set_xlim(*PLACES)
    axis.set_ylim(-10.0, u[-1])
    axis.grid(False)
    mean = np.array([[row[0], row[2]] for row in run["profile"]])
    axis.plot(mean[:, 0], mean[:, 1], color="white", linewidth=2.6, zorder=3)
    axis.plot(mean[:, 0], mean[:, 1], color=INK, linewidth=1.2, zorder=3.1)
    axis.annotate("cold stream", (-8.7, 11.6), xytext=(0, 9), textcoords="offset points", fontsize=7.2, fontfamily=BOLD, color=INK, va="bottom", zorder=5)
    axis.annotate("hot gas", (4.7, 13.4), fontsize=7.2, fontfamily=BOLD, color=INK, ha="right", zorder=5)
    axis.annotate("the mean", (3.2, mean[-1, 1]), xytext=(0, -5), textcoords="offset points", fontsize=6.6, color="white", ha="center", va="top", zorder=5)
    axis.set_xlabel("Place, in mean free paths of the cold gas")
    axis.set_ylabel("Velocity along the flow, in thermal speeds")

    rows = np.array(run["profile"])
    names = run["profile_of"]
    top.set_xlim(*PLACES)
    top.set_ylim(-0.04, 1.42)
    for column, colour, text, spot, by in (
        ("temperature_along", style.NANBU, "temperature along the flow", (-1.35, 1.33), "t"), ("temperature", style.FIFTH, "temperature", (-3.62, 0.66), "t"),
        ("temperature_across", style.FOURTH, "across it", (-0.86, 0.40), "t"), ("density", style.THIRD, "density", (0.22, 0.40), "n"),
    ):
        end = shock_data.warmed(run) if by == "t" else shock_data.run_behind(run)
        values = (rows[:, names.index(column)] - 1.0) / (end - 1.0)
        glow(top, rows[:, 0], values, colour, 1.5, strength=0.7)
        ha = "right" if spot[0] < 0 else "left"
        top.annotate(text, spot, fontsize=7.0, fontfamily=style.MEDIUM, color=mixed(colour, INK, 0.25), ha=ha, va="center")
    top.yaxis.set_major_locator(FixedLocator([0, 1]))
    top.set_yticklabels(["ahead", "behind"])
    top.tick_params(labelbottom=False, length=0)
    top.spines["bottom"].set_visible(False)
    headline(top, "a", "Inside a shock wave at Mach 8", "A hundred million argon atoms, every collision followed. H-DSMC, third order")
    return image


def the_course(axis, runs):
    run, _ = picture_of(runs, "hdsmc-3", "argon")
    course = run["course"]
    density = np.array(course["density"])
    # In the time that an atom of the cold gas takes for a mean free path at
    # the thermal speed, which is the unit of speed in the file.
    times = np.array(course["times"]) / run["mean_free_path"]
    far = density.shape[1] * course["width"]
    image = axis.imshow(density, extent=(0.0, far, times[0], times[-1]), origin="lower", aspect="auto", cmap=FIELD, vmin=0.0, vmax=4.2, interpolation="bicubic", zorder=1)
    axis.contour((np.arange(density.shape[1]) + 0.5) * course["width"], times, density, levels=[0.5 * (1.0 + shock_data.run_behind(run))], colors=["white"], linewidths=1.0, zorder=2)
    axis.grid(False)
    axis.set_xlabel("Distance from the mirror, in mean free paths")
    axis.set_ylabel("Time, in mean free times")
    headline(axis, "b", "Leaving the mirror", "Density by place and time, argon")
    return image


def the_change(axis, runs, name, letter, title, most):
    _, (x, u, bird) = picture_of(runs, "bird-batches", "vhs-argon")
    _, (_, _, other) = picture_of(runs, name, "vhs-argon")
    change = softened(other - bird, 1.3, 1.3) * 100.0
    image = axis.imshow(change.T, extent=(x[0], x[-1], u[0], u[-1]), origin="lower", aspect="auto", cmap=SIGNED, vmin=-most, vmax=most, interpolation="bicubic", zorder=1)
    axis.contour(x, u, np.log10(np.clip(softened(bird, 1.0, 1.0), 1e-6, None)).T, levels=[-2.5, -1.5, -0.5], colors=[(0.1, 0.12, 0.17, 0.28)], linewidths=0.6, linestyles="solid", zorder=2)
    axis.set_xlim(*PLACES)
    axis.set_ylim(-10.0, u[-1])
    axis.grid(False)
    axis.set_xlabel("Place, in mean free paths")
    headline(axis, letter, title, "Change from Bird's, in the model gas")
    print("  %s: at most %.2f%% of the density of the cold gas to a thermal speed" % (name, np.abs(change).max()))
    return image


def bar_of(figure, axis, image, ticks, labels, text):
    bar = figure.colorbar(image, cax=axis, orientation="horizontal")
    bar.set_ticks(ticks)
    bar.set_ticklabels(labels)
    bar.outline.set_visible(False)
    axis.tick_params(labelsize=6.4, length=0, pad=2.5)
    axis.set_xlabel(text, fontsize=6.8, labelpad=2.5)
    axis.xaxis.set_minor_locator(NullLocator())


def main():
    runs = shock_data.waves("shock-pictures-H100-*.json", "shock-own-H100-1e+08.json")
    figure = plt.figure(figsize=(TWO, 1.04 * TWO))
    upper = figure.add_gridspec(3, 1, left=0.085, right=0.985, bottom=0.475, top=0.935, hspace=0.07, height_ratios=(0.36, 1.0, 0.001))
    top, big = figure.add_subplot(upper[0]), figure.add_subplot(upper[1])
    image = the_velocities(big, top, runs)
    bar_of(figure, big.inset_axes([0.025, 0.13, 0.22, 0.024]), image, [-3, -2, -1, 0], ["0.001", "0.01", "0.1", "1"], "atoms to a thermal speed")
    lower = figure.add_gridspec(1, 3, left=0.085, right=0.985, bottom=0.128, top=0.350, wspace=0.27)
    axes = [figure.add_subplot(lower[k]) for k in range(3)]
    image = the_course(axes[0], runs)
    most = 0.9
    for axis, name, letter, title in ((axes[1], "nanbu", "c", "Nanbu's step"), (axes[2], "hdsmc-3", "d", "H-DSMC's, third order")):
        change = the_change(axis, runs, name, letter, title, most)
    for axis, picture, ticks, labels, text in (
        (axes[0], image, [0, 1, 2, 3, 4], "01234", "over the density ahead"), (axes[1], change, [-most, 0, most], ["−%g%%" % most, "0", "+%g%%" % most], "of the cold gas, to a thermal speed"),
        (axes[2], change, [-most, 0, most], ["−%g%%" % most, "0", "+%g%%" % most], "of the cold gas, to a thermal speed"),
    ):
        box = axis.get_position()
        bar_of(figure, figure.add_axes([box.x0 + 0.02, 0.056, box.width - 0.04, 0.009]), picture, ticks, list(labels), text)
    save(figure, "shock-inside")


if __name__ == "__main__":
    main()
