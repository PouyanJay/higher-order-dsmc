"""One formula for what the step does to the gas: figures/one-formula.pdf.

    uv run python figure_one_formula.py

A step leaves the share r of a quantity that relaxes in the time tau. The
coefficient that the gas then has, over its true one, is
(x / 2)(1 + r) / (1 - r) with x the step over tau: a curve for each
method. On the left, the viscosity, the heat conduction and the diffusion
of every gas against that x; on the right, everything that was measured in
every flow against what the formula says of it.
"""

import math

import numpy as np
from matplotlib.ticker import FixedLocator

import stored
import style
from style import INK, QUIET, TWO, badge, fall, glow, headline, plt, save

FOUR = ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3")


def left(name, x):
    if name.startswith("bird"):
        return math.exp(-x)
    order = 1 if name.startswith("nanbu") else int(name.split("-")[1])
    return sum((-x) ** k / math.factorial(k) for k in range(order + 1))


def coefficient(name, x):
    r = left(name, x)
    return 0.5 * x * (1.0 + r) / (1.0 - r)


def coefficients():
    """(method, what, gas, x, measured, its error)."""
    out = []
    of = (
        ("viscosity", "Maxwell molecules", "test-5-maxwell-molecules", "the viscosity, over that of the theory", 0.5),
        ("viscosity", "Maxwell molecules", "test-17-planes", "the viscosity, over that of the theory", 0.5),
        ("viscosity", "hard spheres", "test-5-hard-spheres", "the viscosity, over that of the theory", None),
        ("heat", "Maxwell molecules", "test-6-maxwell-molecules", "the heat conduction, over that of the theory", 1.0 / 3.0),
        ("heat", "hard spheres", "test-6-hard-spheres", "the heat conduction, over that of the theory", None),
        ("diffusion", "argon and helium", "test-13", "the diffusion coefficient, over that of the gas, Strang's splitting", None),
    )
    for what, gas, name, quantity, rate in of:
        found = stored.curves(name, quantity, exactly=True)
        # Nanbu's step leaves 1 - x, and its coefficient is 1 - x / 2: so
        # what the solver predicts of it gives the x of a gas whose step
        # is counted for a bound.
        x_of = {p["x"]: 2.0 * (1.0 - p["predicted"]) for c in found if c["method"] == "nanbu" for p in c["points"]}
        for curve in found:
            if curve["method"] not in FOUR:
                continue
            for p in curve["points"]:
                x = rate * p["x"] if rate else x_of.get(p["x"])
                if x is not None:
                    out.append((curve["method"], what, gas, x, p["measured"]["mean"], p["measured"]["error"]))
    return out


def everything():
    """(method, flow, what the formula says, measured, its error)."""
    out = []
    ratios = (
        ("test-5-maxwell-molecules", "the viscosity", "Shear"), ("test-5-hard-spheres", "the viscosity", "Shear"),
        ("test-6-maxwell-molecules", "the heat conduction", "Heat"), ("test-6-hard-spheres", "the heat conduction", "Heat"),
        ("test-7", "the rate at which the drift decays", "Drift"), ("test-9", "the torque", "Torque"),
        ("test-10-maxwell-molecules", "the momentum", "Wall set in motion"), ("test-10-hard-spheres", "the momentum", "Wall set in motion"),
        ("test-13", "the diffusion coefficient", "Mixing"), ("test-12-fast", "the time of the separation, Strang", "Spin-up"),
        ("test-12-fast", "the time of the spin-up, Strang", "Spin-up"), ("test-11", "the critical speed", "Vortices"),
        ("test-8", "the share of the beam", "Beam"),
    )
    for name, quantity, flow in ratios:
        for curve in stored.curves(name, quantity):
            # Bird's scheme at a very short step is what some of them are
            # held against, and is not one of them.
            if curve["method"] not in FOUR or "at a very short step" in curve["quantity"]:
                continue
            for p in curve["points"]:
                if p["predicted"] is None or p["exact"] is None or not p["measured"]:
                    continue
                by = p["exact"]
                if flow == "Spin-up":
                    # The equations of a fluid do not hold at the wall of
                    # this gas: it is held against Bird's shortest step.
                    by = shortest(name, quantity.split(",")[0], p["x"])[0]
                if flow == "Beam" and p["x"] != 2.25:
                    continue
                error = p["measured"]["error"] / by
                value = p["measured"]["mean"] / by
                out.append((curve["method"], flow, p["predicted"] / by - 1.0, value - 1.0, error))
    return out


def shortest(name, quantity, x):
    """What Bird's scheme gave at its shortest step, at the x nearest."""
    for curve in stored.curves(name, quantity):
        if "at a very short step" in curve["quantity"]:
            points = curve["points"]
            p = points[0] if len(points) == 1 else min(points, key=lambda p: abs(p["x"] - x))
            return p["measured"]["mean"], p["measured"]["error"]
    raise KeyError(quantity)


def of_the_card():
    """The waves of the card, seed by seed made one value."""
    kinds = {}
    for run in stored.card("flow-final-H100-F5*", "second-H100-1e+08-*", "second-after-H100-1e+08*"):
        if run["what"] == "wave" and run["contestant"] in FOUR:
            kinds.setdefault((run["contestant"], run["block"], run.get("gas_of_the_flow"), run["zeta"]), []).append(run)
    out = []
    for (name, *_), runs in kinds.items():
        mean, error = stored.mean_and_error([r["viscosity"] for r in runs])
        out.append((name, "Shear wave, on the card", runs[0]["by_its_step"] - 1.0, mean - 1.0, error))
    return out


SHAPES = {"viscosity": "o", "heat": "s", "diffusion": "D"}


def main():
    figure, (one, two) = plt.subplots(1, 2, figsize=(TWO, 0.50 * TWO), width_ratios=(1.18, 1.0))
    figure.subplots_adjust(left=0.07, right=0.985, bottom=0.12, top=0.855, wspace=0.20)
    one.set_xlim(0.0, 0.545)
    one.set_ylim(-27.0, 7.0)
    ends = {"bird-batches": 0.5, "nanbu": 0.5, "hdsmc-2": 1.0 / 3.0, "hdsmc-3": 0.25}
    for name in FOUR:
        m = style.method(name)
        xs = np.linspace(1e-3, ends[name], 200)
        ys = np.array([100.0 * (coefficient(name, x) - 1.0) for x in xs])
        if name in ("nanbu", "hdsmc-2"):
            fall(one, xs, ys, m.colour, start=0.26, up=name == "nanbu", upto=0.0)
        glow(one, xs, ys, m.colour, 1.6, zorder=3 if name != "hdsmc-3" else 3.6, strength=0.0 if m.badge == "B" else 1.0)
        badge(one, xs[-1], ys[-1], m, across=(11, 0) if name != "hdsmc-3" else (0, -12), size=6.8)
    one.axhline(0.0, color=INK, linewidth=0.9, zorder=1.2)
    found = coefficients()
    for name, what, gas, x, value, error in found:
        m = style.method(name)
        hollow = "hard" in gas
        one.errorbar([x], [100.0 * (value - 1.0)], yerr=[100.0 * error], color=m.colour, marker=SHAPES[what], markersize=4.4,
                     markerfacecolor="white" if hollow else m.colour, markeredgecolor=m.colour if hollow else "white",
                     markeredgewidth=1.1 if hollow else 0.8, elinewidth=0.9, linestyle="none", zorder=5)
    for k, (what, text) in enumerate((("viscosity", "viscosity"), ("heat", "heat conduction"), ("diffusion", "diffusion"), (None, "hard spheres are hollow"))):
        y = -19.2 - 2.0 * k
        one.plot([0.017], [y], marker=SHAPES.get(what, "o"), markersize=4.6, color=QUIET, markerfacecolor=QUIET if what else "white", markeredgecolor=QUIET,
                 markeredgewidth=1.0, linestyle="none", zorder=6)
        one.text(0.028, y - 0.05, text, fontsize=7.0, color=INK, va="center_baseline")
    one.set_xlabel("Step over the time in which the quantity relaxes, $x=\\Delta t/\\tau$")
    one.set_ylabel("Error of the coefficient of the gas (%)", labelpad=3)
    one.yaxis.set_major_locator(FixedLocator([-25, -20, -15, -10, -5, 0, 5]))
    headline(one, "a", "One formula for what the step does", "Three coefficients in three gases: %d measurements, no fitted number" % len(found))

    every = everything() + of_the_card()
    whole = two.inset_axes([0.615, 0.075, 0.37, 0.37])
    for axis, (low, high), size in ((two, (-14.0, 5.5), 4.3), (whole, (-60.0, 26.0), 3.0)):
        axis.set_xlim(low, high)
        axis.set_ylim(low, high)
        axis.fill_between([low, high], [low - 1.0, high - 1.0], [low + 1.0, high + 1.0], color=QUIET, alpha=0.10, linewidth=0, zorder=0.6)
        axis.plot([low, high], [low, high], color=INK, linewidth=0.9, zorder=1)
        for name in FOUR:
            some = [row for row in every if row[0] == name]
            axis.errorbar([100.0 * r[2] for r in some], [100.0 * r[3] for r in some], yerr=[100.0 * r[4] for r in some], linestyle="none",
                          elinewidth=0.8, zorder=3 + (name == "hdsmc-3"), alpha=0.92, **style.method(name).points(size))
        axis.set_aspect("equal", adjustable="box", anchor="W")
        axis.grid(True, axis="both")
    whole.tick_params(labelsize=6.0, length=0, pad=2)
    whole.set_xticks([-50, -25, 0])
    whole.set_yticks([-50, -25, 0])
    whole.set_facecolor("white")
    whole.spines["bottom"].set_visible(False)
    whole.text(0.04, 0.96, "all of them", transform=whole.transAxes, fontsize=6.6, color=QUIET, va="top")
    within = sum(abs(r[3] - r[2]) < 0.01 for r in every)
    two.annotate("1 point either side", (-11.4, -10.4), xytext=(0, 0), textcoords="offset points", fontsize=6.6, color=QUIET, rotation=45, rotation_mode="anchor", va="bottom")
    two.xaxis.set_major_locator(FixedLocator([-10, -5, 0, 5]))
    two.yaxis.set_major_locator(FixedLocator([-10, -5, 0, 5]))
    two.set_xlabel("Error by the formula (%)")
    two.set_ylabel("Error measured (%)", labelpad=3)
    headline(two, "b", "Ten flows", "%d of %d values are within one point of the formula" % (within, len(every)))
    save(figure, "one-formula")
    print("%d coefficients on the left, %d values on the right, %d within a point" % (len(found), len(every), within))
    print(sorted({r[1] for r in every}))


if __name__ == "__main__":
    main()
