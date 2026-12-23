"""How the speed goes with the size of the gas: figures-2/speed-size.pdf.

    uv run python second/speed_size.py

Above, the seconds of the card for a unit of the time of the gas; below,
how many times faster each method is than Bird's scheme in batches. From
data/speeds.csv (speeds.py). In (c) the force between the atoms is argon's
own, each dot is the mean of four rounds on four cards with its error, and
the small pale dots are the third order with the force of Lennard-Jones, in
five rounds.
"""

import math

from look import FULL, INK, PERI, SIZE, THIRD, beside, method, mixed, names as listed, plain, plt, power, put, save, title

from figure_speed_size import PANELS, of, rows

SAID = {10**6: "1 million", 10**7: "10 million", 10**8: "100 million", 10**9: "1 billion"}
TITLES = ("one cell of gas, collisions alone", "a whole flow, cheap collisions", "a whole flow of real argon")


def main():
    every = rows()
    figure = plt.figure(figsize=(FULL, 0.645 * FULL))
    for column, (_, _, block, test, names, (low, high), most) in enumerate(PANELS):
        left = 0.070 + 0.325 * column
        top, over = put(figure, left, 0.034, 0.252, 0.290), put(figure, left, 0.350, 0.252, 0.235)
        top.set_xscale("log")
        top.set_yscale("log")
        over.set_xscale("log")
        lines = {name: of(every, block, test, name) for name in names}
        sizes = sorted({p[0] for found in lines.values() for p in found})
        for axis in (top, over):
            axis.set_xlim(sizes[0] / 1.6, sizes[-1] * 1.6)
        top.set_ylim(low, high)
        over.set_ylim(0.72 if most < 2.0 else 0.0, most)
        over.axhline(1.0, color=INK, linewidth=0.7, zorder=1.5)
        for name in names:
            found, m = lines[name], method(name)
            if not found:
                continue
            at = [p[0] for p in found]
            for axis, values in ((top, [p[1] for p in found]), (over, [p[2] for p in found])):
                axis.plot(at, values, color=m.colour, linewidth=1.0 if m.hollow else 1.4 if name.startswith("hdsmc-3") else 1.1, dashes=(1.2, 2.0) if m.hollow else (None, None), zorder=3)
                axis.plot(at, values, zorder=5 + name.startswith("hdsmc-3"), **m.points(3.9))
            if column == 2 and not name.startswith("bird"):
                over.errorbar(at, [p[2] for p in found], yerr=[p[3] for p in found], linestyle="none", color=m.colour, elinewidth=0.8, zorder=5.5)
        third, bird = next(f for n, f in lines.items() if n.startswith("hdsmc-3")), lines["bird-batches"]
        top.fill_between([p[0] for p in third], [p[1] for p in third], [p[1] for p in bird], color=PERI[2], alpha=0.85, linewidth=0, zorder=1.2)
        if column == 2:
            other = of(every, "P6", test, "hdsmc-3-6")
            over.plot([p[0] for p in other], [p[2] for p in other], linestyle="none", marker="o", markersize=3.0, markerfacecolor=mixed(THIRD, "#ffffff", 0.45), markeredgewidth=0, zorder=5.2)
        for k, p in enumerate(third):
            away = (0, 9) if column == 2 and k == len(third) - 1 else (0, -8.0 if column == 2 else -9.5)
            beside(over, "%.1f×" % p[2], (p[0], p[2]), away, method("hdsmc-3").word, SIZE - 0.2, ha="center")
        plain(top, "x", sizes, [""] * len(sizes))
        plain(over, "x", sizes, [SAID[s] for s in sizes])
        power(top, "y", math.ceil(math.log10(low)), math.floor(math.log10(high)), 2 if column == 0 else 1)
        if most < 2:
            plain(over, "y", [0.8, 1.0, 1.2, 1.4], ["0.8×", "1×", "1.2×", "1.4×"])
        else:
            plain(over, "y", [1, 2, 3, 4], ["1×", "2×", "3×", "4×"])
        over.set_xlabel("particles")
        title(top, "abc"[column], TITLES[column])
        if column == 1:
            listed(top, ("bird-cells", "bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"), (0.065, 0.925), gap=9.8)
        if column == 0:
            top.set_ylabel("seconds for a unit of time")
            over.set_ylabel("times as fast as Bird")
            figure.align_ylabels([top, over])
    save(figure, "speed-size")


if __name__ == "__main__":
    main()
