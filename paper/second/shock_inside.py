"""Inside the shock wave at Mach 8: figures-2/shock-inside.pdf.

    uv run python second/shock_inside.py

(a) How the atoms are spread over the velocities along the flow, place by
place through the wave, in a hundred million argon atoms whose collisions
are followed along their path by argon's own force, by H-DSMC of the third
order, with the density and the temperatures above it; (b) the wave leaving
the mirror, the density by the place and the time; (c) and (d) what the
step of Nanbu's scheme and that of H-DSMC change in the map (a), in
variable hard spheres at the step of 0.8 collisions behind the wave,
against Bird's scheme. Every map is the counts of the run.
"""

import numpy as np

import look
from look import FIFTH, FOURTH, FULL, INK, NANBU, NAVY, PLUM, SIGNED, SIZE, SOFT, THIRD, VIOLET, bar, fine, flat, levels, mixed, painted, plain, plt, put, save, title, words

import shock_data
from figure_shock_inside import PLACES, picture_of, softened

LOW = -10.0


def the_velocities(axis, top, runs):
    run, (x, u, f) = picture_of(runs, "hdsmc-3", "argon")
    level = np.log10(np.clip(softened(f, 0.6, 0.6), 1e-5, None))
    h, v, shown = fine(x, u, level.T, 4)
    painted(axis, h, v, shown, PLUM, -3.6, 0.0)
    h, v, smooth = fine(x, u, softened(level, 1.0, 1.0).T, 3)
    said = lambda s: "%g" % round(10.0 ** s, 4)
    at = lambda places: {np.log10(k): place for k, place in places.items()}
    levels(axis, h, v, smooth, at({0.001: (-6.2, -2.6), 0.003: (-4.6, -2.6), 0.01: (-3.0, -2.6), 0.03: (-1.5, -2.6)}), text=said, colour=NAVY)
    levels(axis, h, v, smooth, at({0.1: (0.0, -2.2), 0.3: (3.6, 4.7)}), text=said, colour="#ffffff")
    axis.set_xlim(*PLACES)
    axis.set_ylim(LOW, u[-1])
    flat(axis)
    mean = np.array([[row[0], row[2]] for row in run["profile"]])
    axis.plot(mean[:, 0], mean[:, 1], color="white", linewidth=2.8, zorder=3)
    axis.plot(mean[:, 0], mean[:, 1], color=NANBU, linewidth=1.3, zorder=3.1)
    words(axis, "the cold stream", (-8.75, 14.35), INK, ha="left")
    words(axis, "the hot gas", (4.8, 13.75), INK, ha="right")
    words(axis, "the mean", (0.75, 4.75), "white", SIZE - 0.2, ha="left")
    plain(axis, "x", [-8, -6, -4, -2, 0, 2, 4])
    plain(axis, "y", [-10, -5, 0, 5, 10, 15])
    axis.set_xlabel("place, in mean free paths of the cold gas")
    axis.set_ylabel("velocity along the flow, in thermal speeds")

    rows, names = np.array(run["profile"]), run["profile_of"]
    top.set_xlim(*PLACES)
    top.set_ylim(-0.06, 1.42)
    for column, colour, text, spot, ha in (
        ("temperature_along", NANBU, "temperature along the flow", (-1.50, 1.28), "right"), ("temperature", FIFTH, "temperature", (-3.45, 0.72), "right"),
        ("temperature_across", FOURTH, "across it", (-0.92, 0.17), "left"), ("density", THIRD, "density", (0.45, 0.46), "left"),
    ):
        end = shock_data.warmed(run) if column != "density" else shock_data.run_behind(run)
        top.plot(rows[:, 0], (rows[:, names.index(column)] - 1.0) / (end - 1.0), color=colour, linewidth=1.25)
        words(top, text, spot, mixed(colour, INK, 0.25), SIZE - 0.3, ha=ha, rim=look.GROUND)
    plain(top, "y", [0, 1], ["ahead", "behind"])
    plain(top, "x", [-8, -6, -4, -2, 0, 2, 4])
    top.tick_params(labelbottom=False)
    title(top, "a", "inside a shock wave at Mach 8: a hundred million argon atoms, by H-DSMC 3")


def the_course(axis, runs):
    run, _ = picture_of(runs, "hdsmc-3", "argon")
    course = run["course"]
    density = np.array(course["density"])
    # In the time that an atom of the cold gas takes for a mean free path at
    # the thermal speed, which is the unit of speed in the file.
    times = np.array(course["times"]) / run["mean_free_path"]
    x = (np.arange(density.shape[1]) + 0.5) * course["width"]
    h, v, z = fine(x, times, softened(density, 0.0, 1.0), 2)
    painted(axis, h, v, z, VIOLET, 1.0, 4.6)
    flat(axis)
    axis.set_xlim(0, 60)
    axis.set_ylim(v[0], v[-1])
    axis.set_xlabel("distance from the mirror, in free paths")
    axis.set_ylabel("time, in mean free times")
    title(axis, "b", "the wave leaves the mirror")


def the_change(axis, runs, name, letter, title_, most):
    _, (x, u, bird) = picture_of(runs, "bird-batches", "vhs-argon")
    _, (_, _, other) = picture_of(runs, name, "vhs-argon")
    change = softened(other - bird, 1.3, 1.3) * 100.0
    h, v, z = fine(x, u, change.T, 3)
    painted(axis, h, v, z, SIGNED, -most, most)
    h, v, z = fine(x, u, np.log10(np.clip(softened(bird, 1.0, 1.0), 1e-6, None)).T, 3)
    levels(axis, h, v, z, [-2.5, -1.5, -0.5], colour=mixed(NAVY, "#ffffff", 0.62), width=0.4)
    axis.set_xlim(*PLACES)
    axis.set_ylim(LOW, u[-1])
    flat(axis)
    plain(axis, "x", [-8, -4, 0, 4])
    plain(axis, "y", [-10, 0, 10])
    words(axis, "%.2f%% at most" % np.abs(change).max(), (PLACES[1] - 0.35, LOW + 2.0), INK, SIZE - 0.6, ha="right", rim="white")
    axis.set_xlabel("place, in mean free paths")
    title(axis, letter, title_)
    print("  %s: at most %.2f%% of the density of the cold gas to a thermal speed" % (name, np.abs(change).max()))


def main():
    runs = shock_data.waves("shock-pictures-H100-*.json", "shock-own-H100-1e+08.json")
    figure = plt.figure(figsize=(FULL, 0.965 * FULL))
    the_velocities(put(figure, 0.062, 0.168, 0.928, 0.385), put(figure, 0.062, 0.030, 0.928, 0.128), runs)
    bar(figure, 0.105, 0.517, 0.175, 0.0115, PLUM, "", "", label="atoms to a thermal speed", ticks=[((np.log10(k) + 3.6) / 3.6, "%g" % k) for k in (0.001, 0.01, 0.1, 1)])
    top, high, wide, most = 0.655, 0.215, 0.255, 0.9
    the_course(put(figure, 0.062, top, wide, high), runs)
    bar(figure, 0.102, 0.932, 0.175, 0.0105, VIOLET, "", "", ticks=[((k - 1) / 3.6, "%g" % k) for k in (1, 2, 3, 4)])
    for k, (name, letter, text) in enumerate((("nanbu", "c", "what Nanbu's step changes"), ("hdsmc-3", "d", "what H-DSMC 3's step changes"))):
        the_change(put(figure, 0.395 + 0.340 * k, top, wide, high), runs, name, letter, text, most)
    bar(figure, 0.600, 0.932, 0.185, 0.0105, SIGNED, "", "", ticks=[(0, "−%g%%" % most), (0.5, "0"), (1, "+%g%%" % most)])
    save(figure, "shock-inside")


if __name__ == "__main__":
    main()
