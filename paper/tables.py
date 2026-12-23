"""The tables of the paper, from the result files: tex/tables/*.tex.

    uv run python tables.py

Each file holds the rows of one table and nothing else; the text around
them is in tex/. No number in them is typed by hand.
"""

import csv
import math
import os
from fractions import Fraction

import numpy as np

import shock_data
import stored
from figure_cylinder import published
from figure_one_formula import coefficient
from style import HERE

OUT = os.path.join(HERE, "tex", "tables")
BIRD, NANBU, SECOND, THIRD = "bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"
FOUR = (BIRD, NANBU, SECOND, THIRD)
CALLED = {BIRD: "Bird", NANBU: "Nanbu", SECOND: "H-DSMC, order 2", THIRD: "H-DSMC, order 3"}


def put(name, rows):
    with open(os.path.join(OUT, name + ".tex"), "w") as f:
        f.write("% Written by paper/tables.py. Do not edit.\n")
        for row in rows:
            f.write(row if isinstance(row, str) else " & ".join(row) + r" \\")
            f.write("\n")
    print("tables/%s.tex: %d rows" % (name, len(rows)))


def signed(value, digits):
    """A number with its sign, and nothing as nothing."""
    text = "%+.*f" % (digits, value)
    return "$0$" if float(text) == 0.0 and digits == 0 else "$%s$" % (text.replace("+", "") if float(text) == 0.0 else text)


def three(value):
    """Three figures of a number, without a power of ten."""
    digits = max(0, 2 - int(math.floor(math.log10(abs(value)))))
    return "%.*f" % (digits, round(value, 2 - int(math.floor(math.log10(abs(value))))))


def within(value, error, digits):
    return "$%.*f\\pm%.*f$" % (digits, value, digits, error)


# The method itself


def stirling(n, k):
    if n == k:
        return 1
    if k < 1 or k > n:
        return 0
    return k * stirling(n - 1, k) + stirling(n - 1, k - 1)


def share(order, group):
    """The share of a group as a list of (power of the step, factor)."""
    return [(k, Fraction((-1) ** (k - group) * math.factorial(group) * stirling(k + 1, group + 1), math.factorial(k))) for k in range(group, order + 1)]


def polynomial(terms):
    out = ""
    for k, factor in terms:
        size = abs(factor)
        power = "" if k == 0 else "\\zeta" if k == 1 else "\\zeta^{%d}" % k
        number = "" if size == 1 and k else str(size.numerator) if size.denominator == 1 else "\\tfrac{%d}{%d}" % (size.numerator, size.denominator)
        out += ("-" if factor < 0 else "+" if out else "") + number + power
    return "$" + out + "$"


def probabilities():
    rows = []
    for order in range(1, 6):
        for group in range(order + 1):
            rows.append((str(order) if group == 0 else "", "$%d$" % group, polynomial(share(order, group))))
        rows.append("\\addlinespace" if order < 5 else "\\relax")
    put("probabilities", rows[:-1])


def rounds():
    """The pairs of each round, in halves of the particles of a cell."""
    rows = []
    for order in range(1, 6):
        longest = Fraction(2, order + 1)
        counts = {}
        for k in range(order, 0, -1):
            a = sum(factor * longest**power for power, factor in share(order, k))
            counts[k] = (a + sum(Fraction(2, l) * counts[l] for l in range(k + 1, order + 1))) / 2
        assert sum(counts.values()) == longest / 2
        rows.append((str(order), "$%s$" % (longest if longest.denominator > 1 else longest.numerator)) + tuple("%.4f" % float(counts[k]) if k in counts else "" for k in range(1, 6)) + ("$%.4f$" % float(longest / 2),))
    put("rounds", rows)


# What a step does to the gas


def curve(name, quantity, method, zeta, number=0):
    """The points of one curve of a test."""
    some = [c for c in stored.curves(name, quantity) if c["method"] == method and c["collision_fraction"] == zeta]
    return some[number]["points"]


def viscosity():
    rows = []
    for what, name, quantity, rate in (
        ("Viscosity", "test-5-maxwell-molecules", "the viscosity, over that of the theory", 0.5),
        ("Conduction", "test-6-maxwell-molecules", "the heat conduction, over that of the theory", 1.0 / 3.0),
        ("Diffusion", "test-13", "the diffusion coefficient, over that of the gas, Strang's splitting", None),
    ):
        for k, method in enumerate(FOUR):
            row = [what if k == 0 else "", CALLED[method]]
            points = {p["x"]: p for c in stored.curves(name, quantity, exactly=True) if c["method"] == method for p in c["points"]}
            for zeta in (0.1, 0.3, 0.5):
                p = points.get(zeta)
                if p is None:
                    row += ["", ""]
                    continue
                if rate:
                    assert abs(coefficient(method, rate * zeta) - p["predicted"]) < 2e-4, (name, method, zeta)
                row += ["%.3f" % p["predicted"], within(p["measured"]["mean"], p["measured"]["error"], 3)]
            rows.append(tuple(row))
        rows.append("\\addlinespace")
    put("coefficients", rows[:-1])


def flows():
    """What each flow was to show by the formula, and what it showed."""

    def ratio(name, quantity, at=None, number=0):
        """(method, step) to what is predicted and measured over the true one."""
        out = {}
        for c in stored.curves(name, quantity):
            if c["method"] not in FOUR or "very short step" in c["quantity"]:
                continue
            for p in c["points"]:
                if c["collision_fraction"] is None:
                    out[(c["method"], p["x"])] = (p["predicted"] / p["exact"], p["measured"]["mean"] / p["exact"], p["measured"]["error"] / p["exact"])
                elif at is None or abs(p["x"] - at) < 0.2:
                    out[(c["method"], c["collision_fraction"])] = (p["predicted"] / p["exact"], p["measured"]["mean"] / p["exact"], p["measured"]["error"] / p["exact"])
        return out

    def over_the_shortest(name, quantity, at=None):
        """The same, over what Bird's scheme gave at its shortest step."""
        begins = quantity.split(", flight")[0].split(", Strang")[0]
        short = [c for c in stored.curves(name, begins) if "very short step" in c["quantity"]][0]["points"]
        base = [p for p in short if at is None or abs(p["x"] - at) < 0.2][0]["measured"]["mean"]
        out = {}
        for c in stored.curves(name, quantity):
            if c["method"] not in FOUR or "very short step" in c["quantity"]:
                continue
            for p in c["points"]:
                if at is not None and abs(p["x"] - at) > 0.2:
                    continue
                zeta = c["collision_fraction"] or p["x"]
                if p["predicted"] is not None:
                    out[(c["method"], zeta)] = (p["predicted"] / base, p["measured"]["mean"] / base, p["measured"]["error"] / base)
        return out

    kinds = (
        ("Viscosity, a sheared gas", ratio("test-5-maxwell-molecules", "the viscosity, over that of the theory")),
        ("Viscosity, a shear wave", ratio("test-5-maxwell-molecules", "the viscosity by the rate")),
        ("Conduction, a heated gas", ratio("test-6-maxwell-molecules", "the heat conduction, over")),
        ("Beam through $2.25$ free paths", ratio("test-8", "the share of the beam", 2.25)),
        ("Decay of a drift, Ar in He", ratio("test-7", "the rate at which the drift decays")),
        ("Mixing of Ar and He", ratio("test-13", "the diffusion coefficient, over that of the gas, Strang")),
        ("Torque between cylinders", over_the_shortest("test-9", "the torque", 1.2107)),
        ("Wall in motion, momentum", over_the_shortest("test-10-maxwell-molecules", "the momentum that the wall has given the gas, over that of the closed form, flight", 100.0)),
        ("Spin-up of Ar and He, its time", over_the_shortest("test-12", "the time of the spin-up, Strang")),
        ("Parting of Ar and He, its time", over_the_shortest("test-12", "the time of the separation, Strang")),
        ("Onset of vortices, its speed", over_the_shortest("test-11", "the critical speed")),
    )
    rows = []
    for words, found in kinds:
        row = [words]
        for method, zeta in ((NANBU, 0.3), (NANBU, 0.5), (SECOND, 0.5), (THIRD, 0.3)):
            if (method, zeta) not in found:
                row += ["", ""]
                continue
            predicted, measured, error = found[(method, zeta)]
            row += [signed(100.0 * (predicted - 1.0), 1), "$%+.1f\\pm%.1f$" % (100.0 * (measured - 1.0), 100.0 * error)]
        rows.append(tuple(row))
    put("flows", rows)


# How fast


def speeds():
    with open(os.path.join(HERE, "data", "speeds.csv")) as f:
        return list(csv.DictReader(f))


def argon():
    rows = []
    every = [r for r in speeds() if r["block"] in ("P6", "P8") and r["per_cell"] == "500" and float(r["step"]) == 2.4 and r["rounds_wait"] != "yes"]
    for gas, words in (("atoms followed along their path", "Lennard-Jones"), ("argon by its own force", "Its own")):
        for k, (method, called) in enumerate((("bird-cells", "Bird, a thread to a cell"), ("bird-batches", "Bird, in batches"), ("nanbu-3", "Nanbu, 3 parts"), ("hdsmc-2-5", "H-DSMC 2, 5 parts"), ("hdsmc-3-6", "H-DSMC 3, 6 parts"))):
            row = [words if k == 0 else "", called]
            for size in (1e6, 1e7, 1e8):
                r = [r for r in every if r["gas"] == gas and float(r["particles"]) == size and r["method"] == method]
                assert len(r) == 1, (gas, size, method, len(r))
                r = r[0]
                row += [three(1000.0 * float(r["seconds_for_a_unit_of_time"]))]
                row += ["$%.2f\\pm%.2f$" % (float(r["over_batches"]), float(r["error_of_over_batches"]))]
            rows.append(tuple(row))
        rows.append("\\addlinespace")
    put("argon", rows[:-1])


def one_cell():
    """The collisions of one cell of gas, by its size and its step."""
    every = [r for r in speeds() if r["block"] == "A"]
    rows = []
    for size, words in ((1e6, "$10^6$"), (1e7, "$10^7$"), (1e8, "$10^8$"), (1e9, "$10^9$")):
        for k, zeta in enumerate((0.1, 0.3, 0.5)):
            row = [words if k == 0 else "", "%.1f" % zeta]
            of = {r["method"]: r for r in every if float(r["particles"]) == size and float(r["step"]) == zeta and r["card"] == "H100"}
            row += [three(1000.0 * zeta * float(of[m]["seconds_for_a_unit_of_time"])) for m in (BIRD, NANBU, SECOND, THIRD)]
            row += ["%.2f" % float(of[m]["over_batches"]) for m in (NANBU, SECOND, THIRD)]
            rows.append(tuple(row))
        rows.append("\\addlinespace")
    put("one-cell", rows[:-1])


# The shock wave and the cylinder


def shock():
    every = shock_data.waves()
    alsmeyer = [(float(r["mach_A"]), float(r["lambda1_over_delta_A"])) for r in shock_data.measured("argon_shock_thickness_alsmeyer1976") if r["mach_A"]]
    dias = {float(r["mach"]): float(r["lambda1_over_delta"]) for r in shock_data.measured("argon_shock_thickness_calculations") if r["model"] == "ab_initio_argon_300K" and r["source"].startswith("Dias")}
    profiles = {float(r["mach"]) for r in shock_data.measured("argon_shock_profiles_alsmeyer1976") if r["source"] == "A"}
    own = {key[2]: key[3] for key in every if key[0] == "argon" and key[1] == THIRD}
    rows, errors = [], []
    for mach, zeta in sorted(own.items()):
        row = ["$%g$" % mach]
        for method in (BIRD, NANBU, SECOND, THIRD):
            runs = every.get(("argon", method, mach, zeta))
            if not runs:
                row.append("")
                continue
            mean, error = stored.mean_and_error([r["path_over_thickness"] for r in runs])
            assert len(runs) == 2, (mach, method, len(runs))
            errors.append(error)
            row.append("%.4f" % mean)
        row.append("%.4f" % dias[mach] if mach in dias else "")
        near = [v for m, v in alsmeyer if abs(m - mach) < 0.025]
        row.append("%.3f" % (sum(near) / len(near)) if near else "")
        if mach in profiles:
            row.append("%.2f" % (100.0 * shock_data.distance(every[("argon", THIRD, mach, zeta)], mach)))
        else:
            row.append("")
        rows.append(tuple(row))
    put("shock", rows)
    # Two runs say little of their own error; all the pairs together do.
    print("  the error of a mean of two waves, from all %d pairs: %.4f" % (len(errors), math.sqrt(sum(e * e for e in errors) / len(errors))))


def cylinder():
    every = {}
    for run in stored.card("stream-H100-*.json"):
        if run["block"] in ("C1", "C3", "C4"):
            every.setdefault(("%g" % float(run["label"]), run["contestant"]), []).append(run)
    names = sorted({key[1] for key in every})
    rows = []
    for label in ("0.25", "0.05", "0.01"):
        for k, (begins, words) in enumerate(((BIRD, "Bird"), ("nanbu", "Nanbu"), ("hdsmc-2", "H-DSMC 2"), ("hdsmc-3", "H-DSMC 3"))):
            runs = [r for name in names if name.startswith(begins) for r in every.get((label, name), [])]
            if not runs:
                continue
            row = [label if k == 0 else "", words]
            for key, top, its in (("drag_over_the_published", "drag_coefficient", "its_error"), ("heat_over_the_published", "heat_at_the_front", "error_of_the_heat")):
                mean = sum(r[key] for r in runs) / len(runs)
                error = math.sqrt(sum((r[its] / r[top]) ** 2 for r in runs)) / len(runs)
                row.append("$%+.2f\\pm%.2f$" % (100.0 * (mean - 1.0), 100.0 * error))
            wall = np.mean([np.array(r["wall"]) for r in runs], axis=0)
            for column, quantity in ((1, "C_P"), (2, "C_F"), (3, "C_H")):
                x, y = published(float(label), quantity)
                ours = np.interp(x, wall[:, 0], wall[:, column])
                row.append("%.1f" % (100.0 * math.sqrt(np.mean((ours - y) ** 2)) / y.max()))
            rows.append(tuple(row))
        rows.append("\\addlinespace")
    put("cylinder", rows[:-1])


def said_in_words(n):
    """A number of particles as it is said."""
    for size, word in ((10**9, "billion"), (10**6, "million")):
        if n >= 0.95 * size:
            return "%s %s" % (("%.2g" % (n / size)).replace("e+02", "00") if n < 99.5 * size else "%.0f" % (n / size), word)
    return "{:,}".format(int(round(n, -2))).replace(",", "\\,")


def campaign():
    """Every run on a card that is kept in ../results/gpu."""
    groups = (
        ("One cell, its collisions alone", ("final-*-A-*", "final-*-B", "final-*-C", "final-*-E")),
        ("One cell, to two mean collision times", ("final-*-D",)),
        ("H-DSMC beside the Runge-Kutta rounds, one cell", ("beside-*",)),
        ("Sheared gas, shear wave, wall set in motion", ("flow-final-*",)),
        ("Other gases, beams, heat, mixing, spinning, vortices", ("second-*",)),
        ("Vortices, for the pictures", ("vortex-*",)),
        ("Argon (Lennard-Jones), a step in one piece", ("path-H100-*", "path-wave-*")),
        ("Argon (both forces), a step in parts", ("path-lean-*", "path-parts-*", "path-again-*")),
        ("Shock wave, two model gases", ("shock-H100-*", "shock-pictures-*")),
        ("Shock wave, argon (Lennard-Jones)", ("shock-argon-*",)),
        ("Shock wave, argon by its own force", ("shock-own-*",)),
        ("Shock wave, H-DSMC beside the Runge-Kutta rounds", ("stages-*",)),
        ("Past a cylinder", ("stream-H100-*",)),
    )
    rows, total = [], 0
    for words, patterns in groups:
        runs = [r for pattern in patterns for r in stored.card(pattern + ".json")]
        sizes = [r["particles"] for r in runs]
        low, high = said_in_words(min(sizes)), said_in_words(max(sizes))
        rows.append((words, low if low == high else "%s to %s" % (low, high), "%d" % len(runs)))
        total += len(runs)
    rows += ["\\midrule", ("All", "", "{:,}".format(total).replace(",", "\\,"))]
    put("campaign", rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    probabilities()
    rounds()
    viscosity()
    flows()
    argon()
    one_cell()
    shock()
    cylinder()
    campaign()


if __name__ == "__main__":
    main()
