"""The tables of the second version of the paper: tex/tables-2/*.tex.

    uv run python second/tables.py

The numbers are those of ../tables.py, out of the same result files. What is
new is how three of them are laid out: the shares of the groups as one
matrix for all the orders, the shock wave in two tables side by side, and
words where a run was not made. Three tables are added, of the runs of SPARTA,
and a row of it in that of the cylinder.
"""

import json
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import numpy as np  # noqa: E402
import tables as first  # noqa: E402

first.OUT = os.path.join(first.HERE, "tex", "tables-2")
first.CALLED = {first.BIRD: "Bird", first.NANBU: "Nanbu", first.SECOND: "H-DSMC 2", first.THIRD: "H-DSMC 3"}
NOT_RUN = r"\multicolumn{2}{c}{\nothing{not run}}"


def put(name, rows):
    with open(os.path.join(first.OUT, name + ".tex"), "w") as f:
        f.write("% Written by paper/second/tables.py. Do not edit.\n")
        for row in rows:
            f.write((row if isinstance(row, str) else " & ".join(row) + r" \\") + "\n")
    print("tables-2/%s.tex: %d rows" % (name, len(rows)))


# The pressure of the stream over half its density and the square of its
# speed. The thesis takes it off the pressure on the wall; it is put back.
OF_THE_STREAM = 2.0 * 1.380649e-23 * 200.0 / (6.63e-26 * 2624.0**2)
as_printed = first.published


def published(label, quantity):
    x, y = as_printed(label, quantity)
    return x, y + (OF_THE_STREAM if quantity == "C_P" else 0.0)


first.published = published


def kept(name):
    with open(os.path.join(first.stored.ROOT, "results", "gpu", name)) as f:
        return json.load(f)["runs"]


def with_words(name, rows):
    """Two empty cells side by side say that the run was not made."""
    out = []
    for row in with_sparta(rows) if name == "cylinder" else rows:
        if not isinstance(row, str) and name in ("coefficients", "flows"):
            cells, row = list(row), []
            while cells:
                if len(row) and cells[:2] == ["", ""]:
                    row.append(NOT_RUN)
                    cells = cells[2:]
                else:
                    row.append(cells.pop(0))
        if not isinstance(row, str) and name == "shock":
            continue
        out.append(row)
    if out:
        put(name, out)
    if name == "shock":
        both(rows)


def both(rows):
    """Mach, Bird, Nanbu, the orders 2 and 3, Dias, Alsmeyer, the density."""
    nothing = r"\nothing{none}"
    put("shock", [(r[0], r[1], r[2], r[3], r[4], r[6] or nothing, r[7] or nothing) for r in rows if r[1]])
    put("shock-calculated", [(r[0], r[4], r[5]) for r in rows if r[5]])


def factors():
    """A group to a row and a power of the step to a column."""
    rows = []
    for group in range(6):
        row = ["%d" % group]
        of = dict(first.share(5, group))
        for power in range(6):
            f = of.get(power)
            if f is None:
                row.append("")
                continue
            size = abs(f)
            number = str(size.numerator) if size.denominator == 1 else r"\tfrac{%d}{%d}" % (size.numerator, size.denominator)
            row.append("$%s%s$" % ("-" if f < 0 else "", number))
        rows.append(tuple(row))
    # A column adds up to nothing, but for the first one.
    for power in range(6):
        assert sum(dict(first.share(5, g)).get(power, Fraction(0)) for g in range(6)) == (1 if power == 0 else 0)
    # Cut after the power m, the rows are the shares of the order m.
    for order in range(1, 6):
        for group in range(order + 1):
            assert first.share(order, group) == [p for p in first.share(5, group) if p[0] <= order]
    put("factors", rows)


def in_digits(n):
    return "{:,}".format(n).replace(",", r"\,")


def sparta_speeds():
    """A step of the sheared gas in SPARTA and in ours, the two in turn on
    one card, on three cards. The paper has the whole step, with SPARTA at
    its fastest. The supplement has the ways that SPARTA was tried in, and
    the collisions alone."""
    cards = []
    for number in (1, 2, 3):
        with open(os.path.join(first.stored.ROOT, "results", "gpu", "sparta-H100-beside-%d.json" % number)) as f:
            told = json.load(f)
        assert not told["stopped"] and told["checks"]["failed"] == 0
        times = {}
        for run in told["runs"]:
            parts, asked = run["seconds_of_the_parts"], run["asked"]
            # What it spends on writing its last line is not a part of a step.
            times[(asked["particles"], asked["per_cell"], asked["plist"], asked["reorder"])] = (
                1000.0 * (run["seconds_per_step"] - parts["Output"]), 1000.0 * parts["Coll"])
        for run in told["ours"]:
            times[(run["particles"], run["per_cell"], run["contestant"])] = (
                1000.0 * run["seconds_per_step"], 1000.0 * run["seconds_of_the_collisions"])
        cards.append(times)
    ways = [(plist, reorder) for plist in ("dense", "flat") for reorder in (10, 100)]
    beside, tried, apart = [], [], []
    print("  particles, in a cell; SPARTA over H-DSMC 3, over our Bird a thread to a cell, the collisions alone; our faster Bird over H-DSMC 3")
    for particles, words in ((10000000, "10 million"), (100000000, "100 million")):
        for k, per_cell in enumerate((50, 500, 5000, 50000)):
            def mean(*of, column=0):
                return float(np.mean([times[(particles, per_cell) + of][column] for times in cards]))

            def over(top, below, column=0):
                """The speed of one over the other, on each card by itself."""
                each = [times[(particles, per_cell) + top][column] / times[(particles, per_cell) + below][column] for times in cards]
                apart.append((max(each) - min(each)) / np.mean(each))
                return float(np.mean(each))

            way = min(ways, key=lambda w: mean(*w))
            bird = min(("bird-cells", "bird-batches"), key=mean)
            begins = [words if k == 0 else "", in_digits(per_cell)]
            beside.append(tuple(
                begins + [in_digits(particles // per_cell), "%.2f" % mean(*way)]
                + ["%.2f" % mean(name) for name in ("bird-cells", "bird-batches", "hdsmc-3")]
                + ["%.1f" % over(way, ("hdsmc-3",)), "%.2f" % over((bird,), ("hdsmc-3",))]
            ))
            tried.append(tuple(
                begins + ["%.2f" % mean(*w) for w in ways]
                + ["%.2f" % mean(*way, column=1), "%.2f" % mean("bird-cells", column=1)]
            ))
            print("  %d %d %s: %.2f %.2f %.2f; %.2f" % (
                particles, per_cell, way, over(way, ("hdsmc-3",)), over(way, ("bird-cells",)), over(way, ("bird-cells",), 1),
                over((bird,), ("hdsmc-3",))))
        beside.append("\\addlinespace")
        tried.append("\\addlinespace")
    put("sparta", beside[:-1])
    put("sparta-speeds", tried[:-1])
    print("  the cards are apart by %.1f per cent of a speed at the most" % (100.0 * max(apart)))
    for name in ("bird-cells", "bird-batches", "hdsmc-3"):
        every = [[times[key][0] for times in cards] for key in cards[0] if key[2:] == (name,)]
        print("  and by %.1f per cent of a time of %s" % (100.0 * max((max(e) - min(e)) / np.mean(e) for e in every), name))


def sparta_at_the_wall(label):
    """The cylinder in SPARTA, in its cells of half a mean free path, held
    against the published numbers as our own runs are."""
    runs = [
        run for name in ("sparta-laptop-cylinder.json", "sparta-H100-cells-0.05.json", "sparta-H100-cells-0.01.json")
        for run in kept(name) if run["label"] == float(label) and run["asked"].get("fine", 1.0) == 2.0
    ]
    assert len(runs) == 1
    run = runs[0]
    row = ["", "Bird, in SPARTA"]
    for key, its in (("drag_over_the_published", "error_of_the_drag"), ("heat_over_the_published", "error_of_the_heat")):
        row.append("$%+.2f\\pm%.2f$" % (100.0 * (run[key] - 1.0), 100.0 * run[its]))
    wall = np.array(run["wall"])
    for column, quantity in ((1, "C_P"), (2, "C_F"), (3, "C_H")):
        x, y = published(float(label), quantity)
        theirs = np.interp(x, wall[:, 0], wall[:, column])
        row.append("%.1f" % (100.0 * math.sqrt(np.mean((theirs - y) ** 2)) / y.max()))
    return tuple(row)


def with_sparta(rows):
    """Behind the schemes of each density, SPARTA."""
    out, label = [], None
    for row in list(rows) + ["\\addlinespace"]:
        if isinstance(row, str):
            out.append(sparta_at_the_wall(label))
        elif row[0]:
            label = row[0]
        out.append(row)
    return out[:-1]


def sparta_cylinder():
    """The cylinder in SPARTA: the drag and the heat at the front against the
    published ones, and the curves along the wall against our Bird's."""
    theirs = {}
    for name in ("sparta-laptop-cylinder.json", "sparta-H100-cylinder-4e7.json", "sparta-H100-cylinder-2e7.json", "sparta-H100-cells-0.05.json", "sparta-H100-cells-0.01.json"):
        for run in kept(name):
            theirs.setdefault(run["label"], []).append(run)
    ours = {}
    for run in first.stored.card("stream-H100-*.json"):
        if run["block"] in ("C1", "C3", "C4") and run["contestant"] == "bird-batches":
            ours.setdefault(run["label"], []).append(run)
    # At the highest density the wake fills slowly. There the run of ours is
    # the one that settled for as long as those of SPARTA.
    ours[0.01] = [r for r in first.stored.card("stream-settle-H100-6e+07.json") if r["settle"] == 146.0]
    assert len(ours[0.01]) == 1
    rows = []
    for label in (0.25, 0.05, 0.01):
        wall = np.mean([np.array(r["wall"]) for r in ours[label]], axis=0)
        for k, run in enumerate(theirs[label]):
            row = ["%g" % label if k == 0 else "", "%.1f" % (run["particles"] / 1e6), "1" if run["asked"].get("fine", 1.0) == 1.0 else r"$\tfrac12$"]
            for key, its in (("drag_over_the_published", "error_of_the_drag"), ("heat_over_the_published", "error_of_the_heat")):
                row.append("$%+.2f\\pm%.2f$" % (100.0 * (run[key] - 1.0), 100.0 * run[its]))
            other = np.array(run["wall"])
            for column in (1, 2, 3):
                # Over strips of two degrees, which both walls are made of.
                both = [[w[(w[:, 0] >= a) & (w[:, 0] < a + 2), column].mean() for a in range(0, 180, 2)] for w in (other, wall)]
                gap = np.array(both[0]) - np.array(both[1])
                row.append("%.2f" % (100.0 * math.sqrt(np.mean(gap**2)) / max(both[1])))
            near = [w[w[:, 0] < 10.0, 3].mean() for w in (other, wall)]
            off = "%+.1f" % (100.0 * (near[0] / near[1] - 1.0))
            row.append("$0.0$" if off in ("-0.0", "+0.0") else "$%s$" % off)
            rows.append(tuple(row))
        rows.append("\\addlinespace")
    put("sparta-cylinder", rows[:-1])


if __name__ == "__main__":
    assert math.factorial(5) == 120
    os.makedirs(first.OUT, exist_ok=True)
    first.put = with_words
    factors()
    first.rounds()
    first.viscosity()
    first.flows()
    first.argon()
    first.one_cell()
    first.shock()
    first.cylinder()
    first.campaign()
    sparta_speeds()
    sparta_cylinder()
