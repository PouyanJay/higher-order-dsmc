"""Molecules that turn, nitrogen and carbon dioxide, whose collisions are
followed along their paths: figures-2/molecules-gas.pdf,
figures-2/molecules-speed.pdf and the tables tex/tables-2/molecules-gas.tex
and tex/tables-2/molecules-speed.tex.

    uv run python second/molecules.py

Everything is read from the files results/gpu/molecules-*.json, and the
measured shock waves from paper/literature/data/nitrogen_shock_*.csv. A file
is the result of one job, and a job had one card; so two runs of one file
ran on one card, and runs of two files on two cards of the same kind.

Six timings are not used, each for the reason given in NOT_USED (and in
gpu/README.md, "What it found"): four of Bird's scheme whose trial of the
ways of making its batches ran out of time before it came to the fastest
way, and two of the order 3 that were cut short by the shorter trial of
the jobs that made those four again. A setting is timed with Bird's scheme
at three steps and the fastest is taken. The order 3 is held against it on
the card of that fastest step where it ran there too, and otherwise the
slower of its timings is taken.
"""

import csv
import glob
import json
import math
import os

import numpy as np

from look import BIRD, FULL, GROUND, INK, PERI, ROOT, PAPER, SECOND, SIZE, SOFT, THIRD, beside, method, mixed, plain, plt, put, save, title, words

RESULTS = os.path.join(ROOT, "results", "gpu")
TABLES = os.path.join(PAPER, "tex", "tables-2")
DATA = os.path.join(PAPER, "literature", "data")
TURNING, FLIGHT = "#c23fae", "#8c8da3"

TRIAL_RAN_OUT = "Bird's scheme without the batches whose pairs are tested first: the trial of the ways ran out of time"
CUT_SHORT = "the order 3, its trial of the ways cut short to 300 seconds"
NOT_USED = {
    ("molecules-M9M11-H100-1e+07.json", "M9-071"): TRIAL_RAN_OUT,
    ("molecules-M10-small-H100-1e+07.json", "M10-083"): TRIAL_RAN_OUT,
    ("molecules-CO2-M9-a-H100-1e+07.json", "M9-156"): TRIAL_RAN_OUT,
    ("molecules-CO2-M9-b-H100-1e+07.json", "M9-157"): TRIAL_RAN_OUT,
    ("molecules-M9M10-again-H100-1e+07.json", "M10-087"): CUT_SHORT,
    ("molecules-CO2-M9-again-H100-1e+07.json", "M9-159"): CUT_SHORT,
}
GAS = {"nitrogen": r"N$_2$", "carbon-dioxide": r"CO$_2$"}
IN_WORDS = {"nitrogen": "Nitrogen", "carbon-dioxide": "Carbon dioxide"}


def every_run():
    """(file, run) for every run that ended."""
    out = []
    for path in sorted(glob.glob(os.path.join(RESULTS, "molecules-*.json"))):
        with open(path) as f:
            for run in json.load(f).get("runs", []):
                if not run.get("stopped"):
                    out.append((os.path.basename(path), run))
    return out


def usable(name, run):
    why = NOT_USED.get((name, run["id"]))
    if why is None:
        return True
    # The reason has to be there in the run itself.
    if why == TRIAL_RAN_OUT and "the tested" in run["way"]:
        raise ValueError("%s of %s did have the tested batches" % (run["id"], name))
    if why == CUT_SHORT and run["trial"] != 300.0:
        raise ValueError("%s of %s had the whole trial" % (run["id"], name))
    return False


def per_unit(run):
    """The seconds of the card for a unit of the time of the gas."""
    return run["seconds_per_step"] / run["time_step"]


# ---- the speed ----

SETTINGS = (
    ("nitrogen", 300.0, 1e6, 500), ("nitrogen", 300.0, 1e7, 500), ("nitrogen", 300.0, 1e7, 50),
    ("nitrogen", 300.0, 1e7, 50000), ("nitrogen", 6000.0, 1e7, 500), ("carbon-dioxide", 300.0, 1e7, 500),
)


def timings():
    runs = [(name, run) for name, run in every_run() if run.get("what") == "timing" and run["block"] in ("M9", "M10", "M12") and usable(name, run)]
    rows = []
    for gas, kelvin, particles, per_cell in SETTINGS:
        here = [(name, run) for name, run in runs if (run["gas"], run["kelvin"], run["particles"], run["per_cell"]) == (gas, kelvin, particles, per_cell)]
        bird = {}
        for name, run in here:
            if run["contestant"] == "bird-batches":
                if run["zeta"] in bird:
                    raise ValueError("Bird's scheme timed twice at %g" % run["zeta"])
                bird[run["zeta"]] = (per_unit(run), name, run["seconds_of_the_collisions"] / run["seconds_per_step"])
        fastest, card, share = min(bird.values())
        third = [(per_unit(run), name) for name, run in here if run["contestant"] == "hdsmc-3-6"]
        beside_it = [t for t, name in third if name == card]
        mine = beside_it[0] if beside_it else max(t for t, _ in third)
        rows.append({
            "gas": gas, "kelvin": kelvin, "particles": particles, "per_cell": per_cell,
            "bird": [bird[z][0] for z in (1.2, 2.4, 4.8)], "fastest": fastest, "third": mine, "thirds": [t for t, _ in third],
            "times": fastest / mine, "one_card": bool(beside_it), "share": share,
        })
    return rows


def ideas():
    """Block M11: the order 3 with each of its two ideas alone, at ten million
    molecules of nitrogen in cells of 500. Against Bird's fastest step of the
    same setting, which was timed on another card."""
    of = {run["id"]: per_unit(run) for name, run in every_run() if run["block"] == "M11" and run.get("what") == "timing"}
    fastest = [r for r in timings() if (r["particles"], r["per_cell"], r["kelvin"]) == (1e7, 500, 300.0) and r["gas"] == "nitrogen"][0]
    # Both ideas together: the order 3 of M9 on the card of these runs.
    cards = {name for name, run in every_run() if run["block"] == "M11"}
    both = [per_unit(run) for name, run in every_run() if name in cards and run["id"] == "M9-073"]
    if len(cards) != 1 or len(both) != 1:
        raise ValueError("M11 is not on one card with the order 3 of M9")
    both = both[0]
    out = [("one step of 0.4,\nrounds that wait", of["M11-099"]), ("the step in six parts,\nrounds that wait", of["M11-102"]),
           ("one step of 0.4,\nrounds that do not wait", of["M11-100"]), ("the step in six parts,\nrounds that do not wait", both)]
    return [(label, seconds, fastest["fastest"] / seconds) for label, seconds in out], fastest["fastest"]


# ---- the gas ----

def falls_to(looks, part):
    """When the difference of the two temperatures has first fallen to
    `part` of what it was, on a line between two looks."""
    first = looks[0][1] - looks[0][2]
    before = None
    for time, flight, turning in (look[:3] for look in looks):
        now = (flight - turning) / first
        if now <= part and before:
            return before[0] + (time - before[0]) * (before[1] - part) / (before[1] - now)
        before = (time, now)
    return float("nan")


def of_the_block(block):
    """{(gas, kelvin or Mach, contestant): (run, file)} of a block."""
    out = {}
    for name, run in every_run():
        if run["block"] == block:
            key = run.get("mach", run["kelvin"]) if block == "M6" else run["kelvin"]
            out[(run["gas"], key, run["contestant"].split("-")[0] + "-" + run["contestant"].split("-")[1])] = (run, name)
    return out


def behind(mach, gamma=1.4):
    """The density and the temperature behind a wave, over those ahead."""
    m2 = mach * mach
    return (gamma + 1) * m2 / ((gamma - 1) * m2 + 2), (2 * gamma * m2 - (gamma - 1)) * ((gamma - 1) * m2 + 2) / ((gamma + 1) ** 2 * m2)


def measured_wave(mach):
    """Alsmeyer's density through the wave, from the slope that his Figure
    9(a) gives against the density: the place is the sum of one over the
    slope, with the middle at nothing."""
    with open(os.path.join(DATA, "nitrogen_shock_slope_alsmeyer1976.csv")) as f:
        rows = [r for r in csv.DictReader(line for line in f if not line.startswith("#")) if float(r["mach"]) == mach]
    rho, slope = np.array([float(r["rho_normalised"]) for r in rows]), np.array([float(r["slope"]) for r in rows])
    r = np.linspace(0.03, 0.97, 4001)
    s = np.interp(r, rho, slope)
    x = np.concatenate([[0.0], np.cumsum(0.5 * (1.0 / s[1:] + 1.0 / s[:-1]) * np.diff(r))])
    return x - np.interp(0.5, r, x), r, slope.max()


def measured_thickness():
    with open(os.path.join(DATA, "nitrogen_shock_thickness_alsmeyer1976.csv")) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(line for line in f if not line.startswith("#"))]


def wave_of(run, mach):
    """The place, the density, the temperature of the flight and that of the
    turning, each over its rise, with the middle of the density at nothing."""
    p = np.array(run["profile"])
    density, warm = behind(mach)
    n = (p[:, 1] - 1.0) / (density - 1.0)
    inside = np.abs(p[:, 0]) < 3.0
    x = p[:, 0] - np.interp(0.5, n[inside], p[inside, 0])
    return x, n, (p[:, 3] - 1.0) / (warm - 1.0), (p[:, 11] - 1.0) / (warm - 1.0)


def gas_table():
    """Three groups of rows, each under a line that says what is measured:
    the gas, its setting, Bird, the orders 2 and 3, what is measured or
    known, and how many times as long Bird's scheme took to the end."""
    four, five, six = of_the_block("M4"), of_the_block("M5"), of_the_block("M6")
    head = lambda text: r"\multicolumn{7}{@{}l}{\emph{%s}} \\" % text
    lines = []

    def times(a, b):
        (bird, name), (mine, other) = a, b
        ratio = "%.2f" % (bird["seconds_to_the_end"] / mine["seconds_to_the_end"])
        return ratio if name == other else ratio + r"$^{\ast}$"

    lines.append(head(r"The turning, cold at first: the time to $1/\mathrm{e}$ of its first gap to the flight, in mean collision times"))
    for gas in ("nitrogen", "carbon-dioxide"):
        temperatures = sorted({k for g, k, _ in four if g == gas})
        for kelvin in temperatures:
            cells = [four[(gas, kelvin, c)] for c in ("bird-batches", "hdsmc-2", "hdsmc-3")]
            fall = ["%.3f" % falls_to(run["looks"], math.exp(-1.0)) for run, _ in cells]
            lines.append(" & ".join([IN_WORDS[gas] if kelvin == temperatures[0] else "", r"%g\,K" % kelvin, *fall, r"\nothing{none}", times(cells[0], cells[2])]) + r" \\")
    lines += [r"\addlinespace", head(r"The viscosity by a shear wave, over that of the force")]
    for kelvin in (300.0, 1000.0):
        a, b = five[("nitrogen", kelvin, "bird-batches")], five[("nitrogen", kelvin, "hdsmc-3")]
        lines.append(" & ".join(["Nitrogen" if kelvin == 300.0 else "", r"%g\,K" % kelvin, "%.3f" % a[0]["viscosity"], r"\nothing{not run}",
                                  "%.3f" % b[0]["viscosity"], "1, the force", times(a, b)]) + r" \\")
    lines += [r"\addlinespace", head(r"The mean free path over the thickness of a shock wave, $\lambda_1/\delta$, against Alsmeyer")]
    bars = measured_thickness()
    for mach in (2.0, 6.1):
        a, b = six[("nitrogen", mach, "bird-batches")], six[("nitrogen", mach, "hdsmc-3")]
        near = [r for r in bars if abs(r["mach"] - mach) < 0.2]
        low, high = min(r["low"] for r in near), max(r["high"] for r in near)
        _, _, steepest = measured_wave(mach)
        lines.append(" & ".join(["Nitrogen" if mach == 2.0 else "", "Mach %.1f" % mach, "%.3f" % a[0]["path_over_thickness"], r"\nothing{not run}",
                                  "%.3f" % b[0]["path_over_thickness"], "%.3f (%.3f to %.3f)" % (steepest, low, high), times(a, b)]) + r" \\")
    return lines


# ---- the figures ----

def the_waves(figure, six):
    for k, mach in enumerate((2.0, 6.1)):
        axis = put(figure, 0.075 + 0.470 * k, 0.050, 0.440, 0.300)
        bird, mine = six[("nitrogen", mach, "bird-batches")][0], six[("nitrogen", mach, "hdsmc-3")][0]
        x, n, flight, turning = wave_of(mine, mach)
        xb, nb, flight_b, turning_b = wave_of(bird, mach)
        axis.fill_between(x, 0.0, n, color=PERI[2], alpha=0.75, linewidth=0, zorder=1.5)
        axis.plot(x, flight, color=FLIGHT, linewidth=1.2, zorder=2.6)
        axis.plot(xb, flight_b, color=BIRD, linewidth=0.6, zorder=2.7)
        axis.plot(x, turning, color=TURNING, linewidth=1.3, zorder=2.8)
        axis.plot(xb, turning_b, color=BIRD, linewidth=0.6, zorder=2.9)
        axis.plot(x, n, color=THIRD, linewidth=1.3, zorder=3)
        axis.plot(xb, nb, color=BIRD, linewidth=0.6, zorder=3.1)
        place, rho, steepest = measured_wave(mach)
        at = np.arange(-7.0, 7.01, 0.5)
        some = (at > place[0]) & (at < place[-1])
        axis.plot(at[some], np.interp(at[some], place, rho), linestyle="none", marker="o", markerfacecolor="white", markeredgecolor=INK,
                  markersize=2.9, markeredgewidth=0.7, zorder=6)
        axis.set_xlim(-7.6, 7.6)
        axis.set_ylim(-0.03, 1.2)
        plain(axis, "x", [-6, -4, -2, 0, 2, 4, 6])
        plain(axis, "y", [0, 0.5, 1], ["0", "0.5", "1"] if k == 0 else [""] * 3)
        title(axis, "ab"[k], "nitrogen at Mach %.1f" % mach)
        axis.set_xlabel("place, in mean free paths of the gas ahead")
        ours = (bird["path_over_thickness"], mine["path_over_thickness"], steepest)
        words(axis, "mean free path over thickness\nBird %.3f, H-DSMC 3 %.3f\nmeasured %.3f" % ours, (0.97, 0.06), SOFT, SIZE - 0.9, ha="right", va="bottom",
              transform=axis.transAxes, linespacing=1.3, rim=PERI[2])
        if k == 0:
            axis.set_ylabel("over its rise through the wave", fontsize=SIZE - 0.6, labelpad=3)
            words(axis, "circles: experiment\nthin black: Bird\ncolour: H-DSMC 3", (0.04, 0.95), SOFT, SIZE - 0.9, ha="left", va="top",
                  transform=axis.transAxes, linespacing=1.3)
        else:
            # The names, where the three curves stand apart.
            def name(curve, at_x, text, colour, away, ha="right"):
                beside(axis, text, (at_x, np.interp(at_x, x, curve)), away, colour, SIZE - 0.4, ha=ha)
            name(flight, -2.35, "temperature\nof the flight", mixed(FLIGHT, INK, 0.45), (-6, 0))
            name(turning, -1.35, "temperature\nof the turning", TURNING, (-6, 0))
            name(n, 0.55, "density", mixed(THIRD, INK, 0.25), (6, -4), ha="left")


def the_turning(figure, four, gas, letter, left, wide, last):
    axis = put(figure, left, 0.475, wide, 0.240)
    temperatures = sorted({k for g, k, _ in four if g == gas})
    shades = [PERI[3], PERI[5], "#12133f"]
    for kelvin, shade in zip(temperatures, shades):
        curve = lambda name: np.array(four[(gas, kelvin, name)][0]["looks"])[:, :3]
        bird = curve("bird-batches")
        axis.plot(bird[:, 0], (bird[:, 1] - bird[:, 2]) / (bird[0, 1] - bird[0, 2]), color=mixed(shade, "#ffffff", 0.62), linewidth=4.6, zorder=2,
                  solid_capstyle="butt")
        for name, style in (("hdsmc-2", (0, (2.2, 1.6))), ("hdsmc-3", "solid")):
            looks = curve(name)
            axis.plot(looks[:, 0], (looks[:, 1] - looks[:, 2]) / (looks[0, 1] - looks[0, 2]), color=shade, linewidth=0.85, linestyle=style, zorder=3)
    for j, (kelvin, shade) in enumerate(zip(temperatures, shades)):
        words(axis, "%g K" % kelvin, (0.96, 0.93 - 0.115 * j), mixed(shade, INK, 0.15), SIZE - 0.3, ha="right", va="top", transform=axis.transAxes)
    axis.set_xlim(0.0, last)
    axis.set_ylim(-0.03, 1.03)
    plain(axis, "x", list(range(0, int(last) + 1, 2 if last > 6 else 1)))
    plain(axis, "y", [0, 0.5, 1], ["0", "0.5", "1"] if letter == "c" else [""] * 3)
    axis.set_xlabel("time, in mean times between collisions")
    title(axis, letter, "%s, the turning cold at first" % IN_WORDS[gas].lower())
    if letter == "c":
        axis.set_ylabel("flight less turning, over the first", fontsize=SIZE - 0.6, labelpad=3)
        words(axis, "wide: Bird\nline: H-DSMC 3\ndashes: H-DSMC 2", (0.04, 0.05), SOFT, SIZE - 0.9, ha="left", va="bottom", transform=axis.transAxes,
              linespacing=1.3)
    return axis


def the_viscosity(figure, five, left, wide):
    axis = put(figure, left, 0.475, wide, 0.240)
    for k, kelvin in enumerate((300.0, 1000.0)):
        for j, name in enumerate(("bird-batches", "hdsmc-3")):
            m = method(name)
            value = five[("nitrogen", kelvin, name)][0]["viscosity"]
            y = 1.25 * k + (0.2 if j == 0 else -0.2)
            axis.plot([value - 0.010, value + 0.010], [y, y], color=mixed(m.colour, "#ffffff", 0.55), linewidth=1.8, zorder=2, solid_capstyle="butt")
            axis.plot([value], [y], zorder=3, **m.points(4.2))
            beside(axis, "%s %.3f" % (m.name, value), (value + 0.010, y), (4, 0), m.word, SIZE - 1.0)
        words(axis, "%g K" % kelvin, (0.9715, 1.25 * k + 0.47), INK, SIZE - 0.3, ha="left")
    axis.axvline(1.0, color=INK, linewidth=0.8, zorder=1.5)
    axis.set_xlim(0.970, 1.058)
    axis.set_ylim(-0.55, 1.85)
    plain(axis, "x", [0.98, 1.0, 1.02, 1.04], ["0.98", "1", "1.02", "1.04"])
    plain(axis, "y", [])
    axis.set_xlabel("viscosity over that of the force")
    title(axis, "e", "nitrogen, the viscosity")


def gas_figure():
    four, five, six = of_the_block("M4"), of_the_block("M5"), of_the_block("M6")
    figure = plt.figure(figsize=(FULL, 0.80 * FULL))
    the_waves(figure, six)
    the_turning(figure, four, "nitrogen", "c", 0.075, 0.275, 8.0)
    the_turning(figure, four, "carbon-dioxide", "d", 0.385, 0.275, 4.0)
    the_viscosity(figure, five, 0.695, 0.290)
    save(figure, "molecules-gas")


def speed_figure():
    rows = timings()
    figure = plt.figure(figsize=(FULL, 0.435 * FULL))
    axis = put(figure, 0.205, 0.045, 0.365, 0.330)
    names = ["nitrogen, 1 million", "nitrogen, 10 million", "\u2026 in cells of 50", "\u2026 in cells of 50 000", "\u2026 at 6000 K", "carbon dioxide, 10 million"]
    for k, (row, name) in enumerate(zip(rows, names)):
        y = len(rows) - 1 - k
        for value, colour, dy in ((row["fastest"], BIRD, 0.17), (row["third"], THIRD, -0.17)):
            axis.barh(y + dy, value, height=0.30, color=colour, linewidth=0, zorder=2)
        beside(axis, "%.2f\u00d7" % row["times"], (row["third"], y - 0.17), (4, -0.5), mixed(THIRD, INK, 0.25), SIZE - 0.1)
        beside(axis, name, (0.0, y), (-6, 0), INK, SIZE - 0.4, ha="right", xycoords=("axes fraction", "data"))
    axis.set_xlim(0, 430)
    axis.set_ylim(-0.6, len(rows) - 0.4)
    plain(axis, "x", [0, 100, 200, 300, 400])
    plain(axis, "y", [])
    axis.set_xlabel("seconds of the card for a unit of the time of the gas")
    title(axis, "a", "the same gas, less time")
    words(axis, "Bird, the fastest of three steps", (0.97, 0.95), BIRD, SIZE - 0.5, ha="right", va="top", transform=axis.transAxes)
    words(axis, "H-DSMC 3, and how many times as fast", (0.97, 0.87), mixed(THIRD, INK, 0.25), SIZE - 0.5, ha="right", va="top", transform=axis.transAxes)

    each, fastest = ideas()
    axis = put(figure, 0.650, 0.045, 0.320, 0.330)
    for k, (label, seconds, times) in enumerate(each):
        y = len(each) - 1 - k
        colour = THIRD if k == len(each) - 1 else mixed(THIRD, "#ffffff", 0.5)
        axis.barh(y - 0.12, times, height=0.36, color=colour, linewidth=0, zorder=2)
        beside(axis, "%.2f\u00d7" % times, (max(times, 1.0), y - 0.12), (4, -0.5), INK, SIZE - 0.1, rim=GROUND)
        beside(axis, label.replace("\n", " "), (0.0, y + 0.30), (2, 0), INK, SIZE - 1.0, ha="left", xycoords=("axes fraction", "data"), rim=GROUND)
    axis.axvline(1.0, color=INK, linewidth=0.8, zorder=3)
    axis.set_xlim(0, 2.75)
    axis.set_ylim(-0.6, len(each) - 0.25)
    plain(axis, "x", [0, 1, 2], ["0", "as Bird", "2\u00d7"])
    plain(axis, "y", [])
    axis.set_xlabel("times as fast as Bird's fastest step")
    title(axis, "b", "nitrogen, 10 million: each idea alone")
    save(figure, "molecules-speed")


def write(name, lines):
    with open(os.path.join(TABLES, name + ".tex"), "w") as f:
        f.write("% Written by paper/second/molecules.py. Do not edit.\n")
        for line in lines:
            f.write(line + "\n")
    print("tables-2/%s.tex: %d rows" % (name, len(lines)))


def speed_table():
    lines = []
    for row in timings():
        lines.append(" & ".join([
            IN_WORDS[row["gas"]], r"%g\,K" % row["kelvin"], "%d million" % round(row["particles"] / 1e6),
            "{:,}".format(row["per_cell"]).replace(",", r"\,"),
            *["%.1f" % b for b in row["bird"]], "%.1f" % row["third"], r"\textbf{%.2f}" % row["times"] + ("" if row["one_card"] else r"$^{\ast}$"),
        ]) + r" \\")
    return lines


def main():
    for row in timings():
        print("%-15s %6g K %.0e %6d  Bird %s  fastest %.2f  order 3 %.2f (of %s)  %.2f times%s" % (
            row["gas"], row["kelvin"], row["particles"], row["per_cell"], ["%.2f" % b for b in row["bird"]], row["fastest"], row["third"],
            ["%.2f" % t for t in row["thirds"]], row["times"], "" if row["one_card"] else ", two cards"))
    each, fastest = ideas()
    for label, seconds, times in each:
        print("M11 %-45s %.2f s, %.2f times Bird's %.2f" % (label.replace("\n", " "), seconds, times, fastest))
    write("molecules-speed", speed_table())
    write("molecules-gas", gas_table())
    gas_figure()
    speed_figure()


if __name__ == "__main__":
    main()
