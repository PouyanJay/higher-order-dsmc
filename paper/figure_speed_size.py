"""How the speed goes with the size of the gas: figures/speed-size.pdf.

    uv run python figure_speed_size.py

Above, the seconds of the card for a unit of the time of the gas; below,
how many times faster each method is than Bird's scheme in batches. From
data/speeds.csv (speeds.py). In (c) the force between the atoms is argon's
own (gpu/argon_force.py), each dot is the mean of four rounds on four cards
with its error, and the small pale dots are the third order with the force
of Lennard-Jones, in five rounds.
"""

import csv
import os

import matplotlib.patheffects as effects
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import style
from style import BOLD, HERE, INK, THIRD, TWO, ends, fall, glow, headline, mixed, plt, save, wash

SAID = {10 ** 6: "1 million", 10 ** 7: "10 million", 10 ** 8: "100 million", 10 ** 9: "1 billion"}
PANELS = (
    ("One cell of gas", "Its collisions alone", "A", lambda r: r["step"] == "0.5", ("bird-cells", "bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"),
     (4e-5, 3e3), 4.3),
    ("A whole flow", "Cells of 500 particles", "F", lambda r: r["per_cell"] == "500" and r["step"] == "0.3" and r["block"] in ("F1", "F3") and r["cost"] == "1",
     ("bird-cells", "bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"), (1.6e-3, 0.8), 1.55),
    ("Real argon, a whole flow", "By its own force, its paths followed", "P8", lambda r: r["per_cell"] == "500" and r["rounds_wait"] != "yes",
     ("bird-cells", "bird-batches", "nanbu-3", "hdsmc-2-5", "hdsmc-3-6"), (1.1e-2, 5.0), 4.3),
)


def rows():
    with open(os.path.join(HERE, "data", "speeds.csv")) as f:
        return [row for row in csv.DictReader(f) if row["card"] == "H100"]


def of(every, block, test, name):
    """By size: the seconds at the best of the steps of the method, and
    the speed over Bird's scheme in batches."""
    out = {}
    for row in every:
        if row["block"].startswith(block) and row["method"] == name and test(row):
            size, seconds = int(row["particles"]), float(row["seconds_for_a_unit_of_time"])
            if size not in out or seconds < out[size][0]:
                out[size] = (seconds, float(row["over_batches"]), float(row["error_of_over_batches"] or 0.0))
    return sorted((size,) + value for size, value in out.items())


def main():
    every = rows()
    figure, axes = plt.subplots(2, 3, figsize=(TWO, 0.66 * TWO), sharex="col", height_ratios=(1.2, 1.0))
    figure.subplots_adjust(left=0.098, right=0.972, bottom=0.085, top=0.885, wspace=0.30, hspace=0.14)
    for column, (title, under, block, test, names, (low, high), most) in enumerate(PANELS):
        top, over = axes[0][column], axes[1][column]
        top.set_xscale("log")
        top.set_yscale("log")
        lines = {name: of(every, block, test, name) for name in names}
        sizes = sorted({p[0] for found in lines.values() for p in found})
        top.set_xlim(sizes[0] / 1.55, sizes[-1] * 2.3)
        top.set_ylim(low, high)
        over.set_ylim(0.8 if most < 2.0 else 0.0, most)
        for name in names:
            found, m = lines[name], style.method(name)
            if not found:
                continue
            at = [p[0] for p in found]
            heavy = 1.9 if name.startswith("hdsmc-3") else 1.4
            for axis, values in ((top, [p[1] for p in found]), (over, [p[2] for p in found])):
                if m.hollow:
                    axis.plot(at, values, color=m.colour, linewidth=1.2, dashes=(1, 2.2), dash_capstyle="round", zorder=2)
                else:
                    # Only the third order has a light: five of them would be a fog.
                    glow(axis, at, values, m.colour, heavy, zorder=3 if m.badge != "3" else 3.6, strength=1.0 if m.badge == "3" else 0.0)
                axis.plot(at, values, linestyle="none", zorder=5 if m.badge != "3" else 6, **m.points(4.8))
            if column == 2 and not name.startswith("bird"):
                over.errorbar(at, [p[2] for p in found], yerr=[p[3] for p in found], linestyle="none", color=m.colour, elinewidth=1.0, capsize=2.0, capthick=1.0, zorder=5.5)
        if column == 2:
            other = of(every, "P6", test, "hdsmc-3-6")
            over.plot([p[0] for p in other], [p[2] for p in other], linestyle="none", marker="o", markersize=3.4, markerfacecolor="#7fa0f5", markeredgewidth=0, zorder=5.2)
            print("third order, argon's own force:", [(p[0], round(p[2], 2), round(p[3], 2)) for p in lines["hdsmc-3-6"]], "Lennard-Jones:", [(p[0], round(p[2], 2), round(p[3], 2)) for p in other])
        # The room between Bird's scheme and the third order is what is won.
        third, bird = next(f for n, f in lines.items() if n.startswith("hdsmc-3")), lines["bird-batches"]
        won = [(p[0], p[1]) for p in bird] + [(p[0], p[1]) for p in reversed(third)]
        wash(top, won, THIRD, 0.16, 0.16)
        fall(over, [p[0] for p in third], [p[2] for p in third], THIRD, start=0.30, upto=1.0)
        for k, p in enumerate(third):
            over.annotate("%.1f×" % p[2], (p[0], p[2]), xytext=(0, 9.5 if column == 2 and k == len(third) - 1 else -11.4 if column == 2 else -13.0), textcoords="offset points", ha="center", fontfamily=BOLD, fontsize=7.4,
                          color=mixed(THIRD, INK, 0.25), zorder=8, path_effects=[effects.withStroke(linewidth=2.2, foreground="white")])
        ends(top, {n: f[-1][1] for n, f in lines.items() if f}, sizes[-1])
        ends(over, {n: f[-1][2] for n, f in lines.items() if f}, sizes[-1])
        for axis in (top, over):
            axis.xaxis.set_major_locator(FixedLocator(sizes))
            axis.xaxis.set_minor_locator(NullLocator())
            axis.yaxis.set_minor_locator(NullLocator())
            axis.xaxis.set_major_formatter(FuncFormatter(lambda v, _: SAID.get(int(round(v)), "%g" % v)))
        over.set_xlabel("Particles")
        headline(top, "abc"[column], title, under)
    axes[0][0].set_ylabel("Seconds of the card for\na unit of time of the gas", linespacing=1.3, labelpad=4)
    axes[1][0].set_ylabel("Times as fast as\nBird in batches", linespacing=1.3)
    figure.align_ylabels(axes[:, 0])
    save(figure, "speed-size")


if __name__ == "__main__":
    main()
