"""The shock wave in argon against the experiment:
figures-2/shock-experiment.pdf.

    uv run python second/shock_experiment.py

(a) The density through waves of five Mach numbers: what was measured
(Alsmeyer 1976) and H-DSMC of the third order in argon whose collisions are
followed along their path, by the force that quantum mechanics gives two of
its atoms; nothing in it is fitted, and each profile has its middle at
nothing. (b) The thickness and (c) the asymmetry against the Mach number,
for the methods and the experiments, and for the force of Lennard-Jones
beside argon's own; the broken line is the thickness that Dias and Sharipov
(2017) computed with argon's own force by Bird's scheme. (d) How far each
method's profile is from the one measured, in a model gas.
"""

import numpy as np

from look import FULL, INK, PERI, SIZE, THIRD, beside, method, mixed, plain, plt, put, save, title, words

import shock_data
from figure_shock_experiment import ALL, MACHS

OTHERS = "#a9abbd"
PALE = mixed(THIRD, "#ffffff", 0.45)
HOLLOW = dict(linestyle="none", marker="o", markerfacecolor="white", markeredgecolor=INK)


def the_profiles(figure, top, wide, high, every):
    at = np.linspace(-7.6, 5.6, 400)
    sets = shock_data.measured("argon_shock_profiles_alsmeyer1976")
    each, gap = (wide - 4 * 0.012) / 5, 0.012
    for k, mach in enumerate(MACHS):
        axis = put(figure, 0.052 + (each + gap) * k, top, each, high)
        runs = every[("argon", "hdsmc-3", mach, 3.2)]
        density = (shock_data.profile(runs, "density", at) - 1.0) / (shock_data.run_behind(runs[0]) - 1.0)
        axis.fill_between(at, 0.0, density, color=PERI[2], alpha=0.75, linewidth=0, zorder=1.5)
        axis.plot(at, density, color=THIRD, linewidth=1.3, zorder=3)
        points = sorted((float(r["x_over_lambda1"]), float(r["rho_normalised"])) for r in sets if float(r["mach"]) == mach and r["source"] == "A")
        x, y = np.array(points).T
        x = x - np.interp(0.5, y, x)
        some = (x > at[0]) & (x < at[-1])
        axis.plot(x[some], y[some], markersize=2.8, markeredgewidth=0.65, zorder=6, **HOLLOW)
        axis.set_xlim(at[0], at[-1])
        axis.set_ylim(0.0, 1.1)
        plain(axis, "x", [-5, 0, 5])
        plain(axis, "y", [0, 0.5, 1], ["0", "0.5", "1"] if k == 0 else [""] * 3)
        words(axis, "Mach %g" % mach, (0.06, 0.90), INK, SIZE, ha="left", transform=axis.transAxes)
        if k == 2:
            title(axis, "a", "density through a wave in argon, lines by H-DSMC 3 and circles by experiment: nothing is fitted")
            axis.set_xlabel("place, in mean free paths of the gas ahead")


def the_numbers(axis, every, key, letter):
    axis.set_xlim(1.0, 9.7)
    grey = dict(linestyle="none", marker="o", markeredgewidth=0, markerfacecolor=OTHERS, zorder=1.4)
    if key == "path_over_thickness":
        axis.set_ylim(0.085, 0.345)
        cloud = []
        for of, column in (("earlier_experiments", "lambda1_over_delta"), ("linzer_hornig1963", "lambda1_over_L"), ("schmidt1969", "lambda1_over_delta")):
            cloud += [(float(r["mach"]), float(r[column])) for r in shock_data.measured("argon_shock_thickness_" + of)]
        best = [(float(r["mach_A"]), float(r["lambda1_over_delta_A"])) for r in shock_data.measured("argon_shock_thickness_alsmeyer1976")]
        axis.plot(*np.array([c for c in cloud if c[0] < 9.6]).T, markersize=2.6, alpha=0.75, **grey)
        title(axis, letter, "free path over thickness")
        plain(axis, "y", [0.1, 0.15, 0.2, 0.25, 0.3])
    else:
        axis.set_ylim(0.86, 1.31)
        rows = shock_data.measured("argon_shock_asymmetry")
        best = [(float(r["mach_A"]), float(r["Q_A"])) for r in rows if r["experiment"].startswith("Alsmeyer")]
        also = [(float(r["mach_A"]), float(r["Q_A"])) for r in rows if r["experiment"].startswith("Schmidt")]
        axis.plot(*np.array(also).T, markersize=3.6, **grey)
        axis.axhline(1.0, color=INK, linewidth=0.7, zorder=1.1)
        title(axis, letter, "asymmetry of the density")
        plain(axis, "y", [0.9, 1.0, 1.1, 1.2, 1.3], ["0.9", "1", "1.1", "1.2", "1.3"])
    last = {}
    for k, name in enumerate(("nanbu", "bird-batches", "hdsmc-3")):
        rows = np.array(shock_data.along_the_mach_numbers(every, "vhs-0.72", name, 0.8, key))
        axis.plot(rows[:, 0], rows[:, 1], color=method(name).colour, zorder=2.5 + 0.3 * k)
        last[name] = rows
    rows = np.array(shock_data.along_the_mach_numbers(every, "followed", "hdsmc-3", 3.2, key))
    axis.plot(rows[:, 0], rows[:, 1], linestyle="none", marker="o", markersize=3.0, markerfacecolor=PALE, markeredgewidth=0, zorder=4.6)
    if key == "path_over_thickness":
        of = [(float(r["mach"]), float(r["lambda1_over_delta"])) for r in shock_data.measured("argon_shock_thickness_calculations") if r["model"] == "ab_initio_argon_300K"]
        x, y = np.array([p for p in sorted(of) if 1.4 < p[0] < 9.6]).T
        axis.plot(x, y, color=INK, linewidth=0.8, dashes=(3.6, 2.0), zorder=4.4)
    rows = np.array(shock_data.along_the_mach_numbers(every, "argon", "hdsmc-3", 3.2, key))
    axis.errorbar(rows[:, 0], rows[:, 1], yerr=rows[:, 2], elinewidth=0.8, zorder=5, **method("hdsmc-3").points(4.6))
    axis.plot(*np.array(best).T, markersize=3.7, markeredgewidth=0.8, zorder=6, **HOLLOW)
    if key == "path_over_thickness":
        # What the marks are, once for both panels.
        for k, (text, marks) in enumerate((
            ("line: the model gas", dict(marker="_", color=THIRD, markersize=7, markeredgewidth=1.3)),
            ("argon's own force", method("hdsmc-3").points(4.6)),
            ("the same, published", dict(marker="_", color=INK, markersize=0)),
            ("Lennard-Jones", dict(marker="o", markersize=3.0, markerfacecolor=PALE, markeredgewidth=0)),
            ("Alsmeyer 1976", dict(markersize=3.7, markeredgewidth=0.8, **HOLLOW)),
            ("other experiments", dict(marker="o", markersize=2.6, markerfacecolor=OTHERS, markeredgewidth=0)),
        )):
            y = 0.1725 - 0.0155 * k
            if k == 2:
                axis.plot([3.55, 4.25], [y, y], color=INK, linewidth=0.8, dashes=(2.4, 1.6), zorder=6)
            else:
                axis.plot([3.9], [y], zorder=6, **{"linestyle": "none", **marks})
            words(axis, text, (4.5, y - 0.0005), INK, SIZE - 1.0, ha="left", va="center_baseline")
        beside(axis, "Nanbu", (3.0, np.interp(3.0, last["nanbu"][:, 0], last["nanbu"][:, 1])), (3, 10), method("nanbu").word, ha="center")
    plain(axis, "x", range(1, 10))
    axis.set_xlabel("Mach number")


def the_distance(axis, every):
    """The root of the mean square of what lies between the profiles and
    Alsmeyer's points, as a share of the rise of the density."""
    axis.set_xlim(1.0, 9.7)
    axis.set_ylim(0.0, 4.1)
    for k, name in enumerate(("nanbu", "bird-batches", "hdsmc-3")):
        rows, m = np.array([(mach, 100.0 * shock_data.distance(every[("vhs-0.72", name, mach, 0.8)], mach)) for mach in ALL]), method(name)
        axis.plot(rows[:, 0], rows[:, 1], color=m.colour, zorder=2.5 + 0.3 * k)
        axis.plot(rows[:, 0], rows[:, 1], zorder=5, **m.points(4.0))
        if name == "nanbu":
            beside(axis, "Nanbu", (6.5, np.interp(6.5, rows[:, 0], rows[:, 1])), (0, 8), m.word, ha="center")
        elif name == "hdsmc-3":
            beside(axis, "Bird and H-DSMC 3", (6.5, np.interp(6.5, rows[:, 0], rows[:, 1])), (0, -10), ha="center")
    plain(axis, "x", range(1, 10))
    plain(axis, "y", [0, 1, 2, 3, 4], ["0", "1%", "2%", "3%", "4%"])
    axis.set_xlabel("Mach number")
    title(axis, "d", "distance from the experiment")


def main():
    every = shock_data.waves()
    figure = plt.figure(figsize=(FULL, 0.705 * FULL))
    the_profiles(figure, 0.034, 0.938, 0.205, every)
    top, high = 0.345, 0.300
    the_numbers(put(figure, 0.052, top, 0.272, high), every, "path_over_thickness", "b")
    the_numbers(put(figure, 0.388, top, 0.272, high), every, "asymmetry", "c")
    the_distance(put(figure, 0.718, top, 0.272, high), every)
    save(figure, "shock-experiment")


if __name__ == "__main__":
    main()
