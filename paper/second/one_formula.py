"""One formula for what the step does to the gas: figures-2/one-formula.pdf.

    uv run python second/one_formula.py

(a) The viscosity, the heat conduction and the diffusion of every gas
against the step over the time in which the flux relaxes: the formula as
lines and the measurements as points. (b) Everything that was measured in
every flow against what the formula says of it.
"""

import numpy as np

from look import FULL, INK, PERI, SIZE, SOFT, beside, method, names, plain, plt, save, title, words

from figure_one_formula import FOUR, SHAPES, coefficient, coefficients, everything, of_the_card


def main():
    figure = plt.figure(figsize=(FULL, 0.47 * FULL))
    one, two = figure.add_axes([0.062, 0.115, 0.455, 0.815]), figure.add_axes([0.605, 0.115, 0.383, 0.815])
    one.set_xlim(0.0, 0.565)
    one.set_ylim(-27.0, 6.2)
    ends = {"bird-batches": 0.5, "nanbu": 0.5, "hdsmc-2": 1.0 / 3.0, "hdsmc-3": 0.25}
    one.axhline(0.0, color=INK, linewidth=0.7, zorder=1.2)
    for name in FOUR:
        m = method(name)
        xs = np.linspace(1e-3, ends[name], 200)
        ys = [100.0 * (coefficient(name, x) - 1.0) for x in xs]
        one.plot(xs, ys, color=m.colour, zorder=3.6 if name == "hdsmc-3" else 3, linewidth=1.5 if name == "hdsmc-3" else 1.1)
        away, ha = {"bird-batches": ((4, 0), "left"), "nanbu": ((4, 0), "left"), "hdsmc-2": ((4, 2), "left"), "hdsmc-3": ((4, -7), "left")}[name]
        beside(one, m.name, (xs[-1], ys[-1]), away, m.word, ha=ha)
    found = coefficients()
    for name, what, gas, x, value, error in found:
        m, hollow = method(name), "hard" in gas
        one.errorbar([x], [100.0 * (value - 1.0)], yerr=[100.0 * error], color=m.colour, marker=SHAPES[what], markersize={"D": 3.3}.get(SHAPES[what], 3.8),
                     markerfacecolor="white" if hollow else m.colour, markeredgecolor=m.colour if hollow else "white", markeredgewidth=0.9 if hollow else 0.45, elinewidth=0.7, linestyle="none", zorder=5)
    for k, (what, text) in enumerate((("viscosity", "viscosity"), ("heat", "heat conduction"), ("diffusion", "diffusion"), (None, "hollow: hard spheres"))):
        y = -18.2 - 2.15 * k
        one.plot([0.020], [y], marker=SHAPES.get(what, "o"), markersize=3.9, color=SOFT, markerfacecolor=SOFT if what else "white", markeredgecolor=SOFT, markeredgewidth=0.8, linestyle="none", zorder=6)
        words(one, text, (0.034, y - 0.1), ha="left", va="center_baseline", size=SIZE - 0.3)
    plain(one, "x", [0, 0.1, 0.2, 0.3, 0.4, 0.5])
    plain(one, "y", [-25, -20, -15, -10, -5, 0, 5], ["−25%", "−20%", "−15%", "−10%", "−5%", "0", "5%"])
    one.set_xlabel("step over the time in which the flux relaxes, $x=\\Delta t/t_q$")
    title(one, "a", "error of three coefficients of the gas")

    every = everything() + of_the_card()
    whole = two.inset_axes([0.605, 0.075, 0.37, 0.37])
    for axis, (low, high), size in ((two, (-14.0, 5.5), 3.5), (whole, (-60.0, 26.0), 2.4)):
        axis.set_xlim(low, high)
        axis.set_ylim(low, high)
        axis.fill_between([low, high], [low - 1.0, high - 1.0], [low + 1.0, high + 1.0], color=PERI[2], alpha=0.75, linewidth=0, zorder=1.1)
        axis.plot([low, high], [low, high], color=INK, linewidth=0.7, zorder=1.2)
        for name in FOUR:
            some = [row for row in every if row[0] == name]
            axis.errorbar([100.0 * r[2] for r in some], [100.0 * r[3] for r in some], yerr=[100.0 * r[4] for r in some], elinewidth=0.6, zorder=3 + (name == "hdsmc-3"), **method(name).points(size))
        axis.set_aspect("equal", adjustable="box", anchor="C")
    whole.set_facecolor("white")
    whole.grid(False)
    for side in whole.spines.values():
        side.set_visible(True)
        side.set_linewidth(0.6)
    plain(whole, "x", [-50, 0], ["−50%", "0"])
    plain(whole, "y", [-50, 0], ["−50%", "0"])
    whole.tick_params(labelsize=SIZE - 1.4, pad=1.6)
    words(whole, "all of them", (-57, 19.5), SOFT, SIZE - 1.0, ha="left")
    within = sum(abs(r[3] - r[2]) < 0.01 for r in every)
    beside(two, "one point either side", (-12.2, -11.2), (0, 0), SOFT, SIZE - 0.8, rotation=45, rotation_mode="anchor", ha="left", va="bottom")
    names(two, FOUR, (0.045, 0.945), gap=10.5)
    ticks = [-10, -5, 0, 5]
    for which in "xy":
        plain(two, which, ticks, ["−10%", "−5%", "0", "5%"])
    two.set_xlabel("error by the formula")
    two.set_ylabel("error measured", labelpad=1)
    title(two, "b", "ten flows: %d of %d values within one point" % (within, len(every)))
    save(figure, "one-formula")
    print("%d coefficients, %d values, %d within a point" % (len(found), len(every), within))


if __name__ == "__main__":
    main()
