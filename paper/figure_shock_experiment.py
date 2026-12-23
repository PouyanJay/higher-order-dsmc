"""The shock wave in argon against the experiment: figures/shock-experiment.pdf.

    uv run python figure_shock_experiment.py

(a) The density through waves of five Mach numbers: what was measured
(Alsmeyer 1976) and H-DSMC of the third order in argon whose collisions are
followed along their path, by the force that quantum mechanics gives two of
its atoms (gpu/argon_force.py); nothing in it is fitted, and each profile
has its middle at nothing. (b) The thickness and (c) the asymmetry against
the Mach number, for the methods and the experiments, and for the force of
Lennard-Jones beside argon's own; the broken line is the thickness that
Dias and Sharipov (2017) computed with argon's own force by Bird's scheme.
(d) How far each method's profile is from the one measured, in a model gas
whose viscosity grows as T to the 0.72.
"""

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import shock_data
import style
from style import BOLD, INK, TWO, ends, fall, glow, headline, mixed, plt, save

MACHS = (1.55, 2.31, 3.8, 6.5, 9.0)
ALL = (1.55, 2.05, 2.31, 3.38, 3.8, 6.5, 9.0)
PALE = "#7fa0f5"
SHADES = style._map("mach", "#3b6cf0", "#7a4fd8", "#c93a86", "#ee5a3c", "#f59a2f")


def colour_of(k, n=len(MACHS)):
    return SHADES(k / (n - 1.0))


def the_profiles(axis, every):
    apart = 17.5
    at = np.linspace(-9.0, 6.5, 400)
    axis.set_xlim(-10.0, apart * (len(MACHS) - 1) + 7.5)
    axis.set_ylim(-0.03, 1.12)
    sets = shock_data.measured("argon_shock_profiles_alsmeyer1976")
    for k, mach in enumerate(MACHS):
        runs = every[("argon", "hdsmc-3", mach, 3.2)]
        density = (shock_data.profile(runs, "density", at) - 1.0) / (shock_data.run_behind(runs[0]) - 1.0)
        here, colour = apart * k, colour_of(k)
        # The middle of the fall below each curve is the room of its wave.
        fall(axis, at + here, density, colour, depth=0.9, start=0.36)
        glow(axis, at + here, density, colour, 1.8)
        points = sorted((float(r["x_over_lambda1"]), float(r["rho_normalised"])) for r in sets if float(r["mach"]) == mach and r["source"] == "A")
        x, y = np.array(points).T
        x = x - np.interp(0.5, y, x)
        some = (x > at[0]) & (x < at[-1])
        axis.plot(x[some] + here, y[some], linestyle="none", marker="o", markersize=2.9, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=0.7, zorder=6)
        axis.text(here - 8.8, 0.88, "Mach %g" % mach, fontfamily=BOLD, fontsize=8.2, color=mixed(colour, INK, 0.2), va="center")
    # A measure of the places, in the place of an axis of them.
    axis.plot([apart - 8.4, apart - 3.4], [0.63, 0.63], color=INK, linewidth=1.4, solid_capstyle="butt", zorder=5)
    axis.annotate("5 mean\nfree paths", (apart - 8.4, 0.63), xytext=(0, 4), textcoords="offset points", ha="left", fontsize=6.8, color=INK, linespacing=1.25)
    axis.plot([2 * apart - 7.9], [0.69], marker="o", markersize=2.9, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=0.7)
    axis.text(2 * apart - 6.9, 0.69, "experiment", fontsize=7.0, va="center_baseline")
    axis.plot([2 * apart - 8.6, 2 * apart - 7.2], [0.59, 0.59], color=colour_of(2), linewidth=1.9)
    axis.text(2 * apart - 6.9, 0.59, "H-DSMC 3", fontsize=7.0, va="center_baseline")
    axis.xaxis.set_major_locator(NullLocator())
    axis.yaxis.set_major_locator(FixedLocator([0, 0.5, 1.0]))
    axis.set_ylabel("Density through the wave")
    headline(axis, "a", "Argon through a shock wave", "H-DSMC of order 3, every collision followed, by the force that quantum mechanics gives. Nothing is fitted.")


def the_numbers(axis, every, key, letter):
    axis.set_xlim(1.0, 9.9)
    cloud = []
    if key == "path_over_thickness":
        axis.set_ylim(0.10, 0.355)
        for r in shock_data.measured("argon_shock_thickness_earlier_experiments"):
            cloud.append((float(r["mach"]), float(r["lambda1_over_delta"])))
        for r in shock_data.measured("argon_shock_thickness_linzer_hornig1963"):
            cloud.append((float(r["mach"]), float(r["lambda1_over_L"])))
        for r in shock_data.measured("argon_shock_thickness_schmidt1969"):
            cloud.append((float(r["mach"]), float(r["lambda1_over_delta"])))
        best = [(float(r["mach_A"]), float(r["lambda1_over_delta_A"])) for r in shock_data.measured("argon_shock_thickness_alsmeyer1976")]
        cloud = [c for c in cloud if c[0] < 9.6]
        axis.scatter(*np.array(cloud).T, s=13, color="#aab1bf", alpha=0.45, linewidth=0, zorder=1.4)
        axis.set_ylabel("Mean free path over the thickness")
        headline(axis, letter, "How thin the wave is", "Against the Mach number")
    else:
        axis.set_ylim(0.86, 1.31)
        rows = shock_data.measured("argon_shock_asymmetry")
        best = [(float(r["mach_A"]), float(r["Q_A"])) for r in rows if r["experiment"].startswith("Alsmeyer")]
        also = [(float(r["mach_A"]), float(r["Q_A"])) for r in rows if r["experiment"].startswith("Schmidt")]
        axis.scatter(*np.array(also).T, s=22, color="#aab1bf", alpha=0.8, linewidth=0, zorder=1.4)
        axis.axhline(1.0, color=INK, linewidth=0.8, zorder=1.1)
        axis.set_ylabel("Asymmetry of the density")
        headline(axis, letter, "How lopsided it is", "Ahead of the middle over behind")
    last = {}
    for name in ("nanbu", "bird-batches", "hdsmc-3"):
        m = style.method(name)
        rows = np.array(shock_data.along_the_mach_numbers(every, "vhs-0.72", name, 0.8, key))
        if len(rows):
            glow(axis, rows[:, 0], rows[:, 1], m.colour, 1.5, zorder={"1": 2.5, "B": 2.8, "3": 3.2}[m.badge], strength=0.8 if m.badge in "13" else 0.0)
            last[name] = rows[-1, 1]
    ends(axis, last, rows[-1, 0], away=12.0)
    rows = np.array(shock_data.along_the_mach_numbers(every, "followed", "hdsmc-3", 3.2, key))
    axis.plot(rows[:, 0], rows[:, 1], linestyle="none", marker="o", markersize=3.4, markerfacecolor=PALE, markeredgewidth=0, zorder=4.6)
    if key == "path_over_thickness":
        of = [(float(r["mach"]), float(r["lambda1_over_delta"])) for r in shock_data.measured("argon_shock_thickness_calculations") if r["model"] == "ab_initio_argon_300K"]
        x, y = np.array([p for p in sorted(of) if 1.4 < p[0] < 9.6]).T
        axis.plot(x, y, color=INK, linewidth=0.9, linestyle=(0, (4, 2.2)), zorder=4.4)
    rows = np.array(shock_data.along_the_mach_numbers(every, "argon", "hdsmc-3", 3.2, key))
    axis.errorbar(rows[:, 0], rows[:, 1], yerr=rows[:, 2], linestyle="none", elinewidth=0.9, zorder=5, **style.method("hdsmc-3").points(5.4))
    axis.scatter(*np.array(best).T, s=21, facecolor="white", edgecolor=INK, linewidth=1.0, zorder=6)
    if key == "path_over_thickness":
        # What the marks are, once for both panels.
        for k, (words, marks) in enumerate((
            ("lines: the model gas", dict(marker="_", color=style.THIRD, s=60, linewidth=1.8)),
            ("argon's own force", dict(marker="o", facecolor=style.THIRD, edgecolor="white", s=30, linewidth=0.8)),
            ("the same, published", dict(marker="$--$", color=INK, s=70, linewidth=0.5)),
            ("Lennard-Jones", dict(marker="o", color=PALE, s=13, linewidth=0)),
            ("Alsmeyer 1976", dict(marker="o", facecolor="white", edgecolor=INK, s=21, linewidth=1.0)),
            ("other experiments", dict(marker="o", color="#aab1bf", alpha=0.7, s=16, linewidth=0)),
        )):
            y = 0.1855 - 0.0155 * k
            axis.scatter([3.0], [y], zorder=6, **marks)
            axis.text(3.4, y, words, fontsize=6.5, color=INK, va="center_baseline")
    axis.xaxis.set_major_locator(FixedLocator(range(1, 10)))
    axis.set_xlabel("Mach number")
    axis.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % round(v, 3)))


def the_distance(axis, every):
    """How far the profiles are from those measured, the root of the mean
    square over Alsmeyer's points, as a share of the rise of the density."""
    axis.set_xlim(1.0, 9.9)
    axis.set_ylim(0.0, 4.2)
    last = {}
    for name in ("nanbu", "bird-batches", "hdsmc-3"):
        m = style.method(name)
        rows = np.array([(mach, 100.0 * shock_data.distance(every[("vhs-0.72", name, mach, 0.8)], mach)) for mach in ALL])
        if m.badge == "1":
            fall(axis, rows[:, 0], rows[:, 1], m.colour, depth=0.8, start=0.28)
        glow(axis, rows[:, 0], rows[:, 1], m.colour, 1.5, zorder={"1": 2.5, "B": 2.8, "3": 3.2}[m.badge], strength=0.0 if m.badge == "B" else 0.8)
        axis.plot(rows[:, 0], rows[:, 1], linestyle="none", zorder=5, **m.points(4.6))
        last[name] = rows[-1, 1]
    ends(axis, last, 9.0, away=12.0)
    axis.xaxis.set_major_locator(FixedLocator(range(1, 10)))
    axis.set_xlabel("Mach number")
    axis.set_ylabel("Distance of the profile (%)")
    headline(axis, "d", "Off the experiment", "Model gas (T$^{0.72}$), step of 0.8")


def main():
    every = shock_data.waves()
    figure = plt.figure(figsize=(TWO, 0.80 * TWO))
    upper = figure.add_gridspec(1, 1, left=0.072, right=0.985, bottom=0.625, top=0.912)
    lower = figure.add_gridspec(1, 3, left=0.072, right=0.985, bottom=0.082, top=0.452, wspace=0.31)
    the_profiles(figure.add_subplot(upper[0]), every)
    the_numbers(figure.add_subplot(lower[0]), every, "path_over_thickness", "b")
    the_numbers(figure.add_subplot(lower[1]), every, "asymmetry", "c")
    the_distance(figure.add_subplot(lower[2]), every)
    save(figure, "shock-experiment")


if __name__ == "__main__":
    main()
