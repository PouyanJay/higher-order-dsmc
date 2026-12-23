"""Every speed that was measured on a graphics processor, in one table.

    python3 paper/speeds.py

Reads every result file under results/gpu and writes paper/data/speeds.csv,
one row for each contestant in each gas, and paper/data/speeds.md, the
same for reading. A row has the seconds of the card for a unit of the time
of the gas (for a gas in one cell, for a mean collision time), and how
many times faster that is than Bird's scheme run in each of two ways on
the same card:

  over batches: all the pairs of the gas made in batches, one batch after
                another, at the best of the steps that were timed;
  over a thread to a cell: one thread makes the pairs of one cell in turn.

Where a run has three sets of steps timed, `spread` is half the distance
between the slowest and the fastest over the middle one. A run that was
made again takes the place of the earlier one, as in the tables under
results/gpu.

Argon's runs of block P6 were made in five rounds, each on a card of its
own (the files path-lean-one, path-lean and path-again). Where there are
rounds, how many times faster a method is comes from each round by itself,
since in a round all the methods had the one card, and `error` is the
error of the mean of the rounds.
"""

import csv
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), "results", "gpu")
OUT = os.path.join(HERE, "data")

NAMES = {
    "bird-cells": "Bird, a thread to a cell", "bird-batches": "Bird, in batches",
    "nanbu": "Nanbu", "hdsmc-2": "H-DSMC, 2nd order", "hdsmc-3": "H-DSMC, 3rd order",
    "hdsmc-4": "H-DSMC, 4th order", "hdsmc-5": "H-DSMC, 5th order",
    "nanbu-3": "Nanbu, a step in 3 parts", "nanbu-6": "Nanbu, a step in 6 parts",
    "nanbu-16": "Nanbu, a step in 16 parts", "nanbu-160": "Nanbu, a step in 160 parts",
    "hdsmc-2-5": "H-DSMC, 2nd order, a step in 5 parts", "hdsmc-2-6": "H-DSMC, 2nd order, a step in 6 parts",
    "hdsmc-3-6": "H-DSMC, 3rd order, a step in 6 parts",
}
WHAT = {
    "A": "one cell, by its size", "B": "many cells, collisions alone", "C": "one cell, by the cost of a collision",
    "D": "one cell, to two mean collision times", "E": "one cell, on the second card",
    "F1": "a whole flow, by its size", "F2": "a whole flow, by the size of a cell",
    "F3": "a whole flow, small", "F4": "a wall set in motion, to its end",
    "F5": "a shear wave, to its end", "F6": "a whole flow, a costly made-up collision",
    "F7": "a whole flow, on the second card", "V": "the sheared gas, settled",
    "G": "gases", "H": "a heated gas", "B2": "a beam", "D2": "two gases adrift, no flight",
    "M": "two gases left to mix", "T": "between two cylinders", "R": "vortices", "S": "a mixture spun up",
    "P1": "argon, by the size of the gas", "P2": "argon, by the size of a cell",
    "P3": "argon, by the length of a step", "P4": "argon, paths in finer strides",
    "P5": "argon, a shear wave to its end", "P6": "argon, a step in parts and rounds that do not wait",
    "P7": "argon, a shear wave to its end, a step in parts",
    "P8": "argon by its own force, a step in parts",
    "C1": "past a cylinder", "C3": "past a cylinder, a denser stream", "C4": "past a cylinder, a rarer stream",
    "C5": "past a cylinder, longer steps", "C6": "past a cylinder, more particles",
}
FIELDS = (
    "card", "block", "what", "flow", "gas", "particles", "cells", "per_cell", "cost", "stride", "method", "step",
    "rounds_wait", "seconds_for_a_unit_of_time", "over_batches", "over_a_thread_to_a_cell",
    "error_of_over_batches", "error_of_over_a_thread_to_a_cell",
    "collisions_over_batches", "collisions_over_a_thread_to_a_cell", "spread", "runs", "way", "collisions_each_step",
)


# Files with a figure of their own: the shock wave, the other scheme beside
# H-DSMC, the picture of the vortices, and the lengths of argon's paths. And
# the runs of SPARTA, with those of ours beside them, which have a table.
# And the molecules that turn, which paper/second/molecules.py reads with
# rules of its own (some timings left out by name, the cards kept apart).
APART = (
    "flow-first", "shock-", "stream-dense-trial", "stream-settle", "stages-", "beside-", "vortex-", "path-lengths", "sparta-",
    "molecules-",
)


def name_of(method):
    """In words; the schemes that take a step in some parts by rule."""
    if method in NAMES:
        return NAMES[method]
    whole, parts = method.rsplit("-", 1)
    return "%s, a step in %s parts" % (NAMES[whole], parts)


def place_of(method):
    """Among the rows of a gas: by the order, then by the parts of a step."""
    names = list(NAMES)
    if method in names:
        return names.index(method), 0
    whole, parts = method.rsplit("-", 1)
    return names.index(whole), int(parts)


def files():
    """The files in the order in which a later run replaces an earlier."""
    first = lambda path: "-after-" in path or "path-lean" in path
    paths = [p for p in glob.glob(os.path.join(RESULTS, "*.json")) if not os.path.basename(p).startswith(APART)]
    return sorted(paths, key=lambda p: (first(p), p))


def read():
    runs = {}
    for path in files():
        with open(path) as f:
            out = json.load(f)
        family = os.path.basename(path).split("-")[0]
        for run in out["runs"]:
            if "stopped" in run:
                continue
            run["family"] = family
            if family == "second" and run["block"] in ("B", "D"):
                run["block"] += "2"
            # The flow past a cylinder has runs without Bird's scheme, and the
            # other scheme of rounds, which has a figure of its own.
            if family == "stream" and (run["block"] == "C2" or run["contestant"].startswith("stages")):
                continue
            card = run["card"].split(",")[0]
            runs[(family, card, run["id"], run["seed"])] = run
    return list(runs.values())


def the_gas_of(run):
    """What has to be the same for two contestants to be compared."""
    per_cell = run.get("per_cell") or run["particles"] // run["cells"]
    step = None if run.get("long_step") or run["block"] in ("D", "F2") else run["zeta"]
    if run.get("flow") == "stream":
        # The flight of a longer step has an error of its own there.
        step = run["time_step"]
    if run["block"] == "R":
        step = (step, run.get("speed"))
    return (
        run["card"].split(",")[0], run["block"], run.get("what", "timing"), run.get("flow", "one cell"),
        run.get("gas_of_the_flow", "Maxwell molecules"), run["particles"], run["cells"], per_cell, run["cost"],
        run.get("stride", ""), step,
    )


def costs(run):
    """The seconds of the card for a unit of the time of the gas, of all
    of a step and of its collisions alone."""
    if "seconds_to_the_end" in run:
        return run["seconds_to_the_end"], None
    if "seconds_to_the_time" in run:
        return run["seconds_to_the_time"] / 2.0, None
    if "seconds_per_step" not in run:
        return None, None
    unit = run.get("time_step") or run["zeta"]
    alone = run.get("seconds_of_the_collisions")
    return run["seconds_per_step"] / unit, None if alone is None else alone / unit


def spread(run):
    sets = sorted(run.get("sets", []))
    return 0.5 * (sets[-1] - sets[0]) / sets[len(sets) // 2] if len(sets) > 1 else None


def error(values):
    """Of the mean of some rounds, if there are some."""
    values = [v for v in values if v is not None]
    if len(values) < 2:
        return None
    middle = sum(values) / len(values)
    return math.sqrt(sum((v - middle) ** 2 for v in values) / (len(values) - 1) / len(values))


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


def table(runs):
    gases = {}
    for run in runs:
        if costs(run)[0] is not None:
            gases.setdefault(the_gas_of(run), []).append(run)
    rows = []
    for gas, of_the_gas in sorted(gases.items(), key=lambda item: min(r["id"] for r in item[1])):
        kinds = {}
        for run in of_the_gas:
            waits = "waited" in run and run["waited"]
            kinds.setdefault((run["contestant"], run["zeta"], waits), []).append(run)
        found = {kind: (mean([costs(r)[0] for r in some]), mean([costs(r)[1] for r in some])) for kind, some in kinds.items()}
        rounds = {kind: {r["seed"]: costs(r) for r in some} for kind, some in kinds.items()}
        in_rounds = gas[1] in ("P6", "P8")

        def best(name, which, seed=None):
            """Of the steps that Bird's scheme was timed at, over all the
            rounds or in one of them."""
            if seed is None:
                values = [value[which] for kind, value in found.items() if kind[0] == name]
            else:
                values = [of[seed][which] for kind, of in rounds.items() if kind[0] == name and seed in of]
            values = [v for v in values if v is not None]
            return min(values) if values else None

        def times(name, which, kind):
            """How many times faster, in each round."""
            out = []
            for seed, mine in rounds[kind].items():
                theirs = best(name, which, seed if in_rounds else None)
                if theirs and mine[which]:
                    out.append(theirs / mine[which])
            return out

        for kind, some in sorted(kinds.items(), key=lambda item: (place_of(item[0][0]), item[0][1], item[0][2])):
            whole, alone = found[kind]

            def over(name, which, mine):
                if in_rounds:
                    return mean(times(name, which, kind))
                return best(name, which) / mine if mine and best(name, which) else None

            of_the_error = (lambda name: error(times(name, 0, kind))) if in_rounds else (lambda name: None)
            in_parts = some[0]["block"] in ("P6",)
            rows.append({
                "card": gas[0].replace("NVIDIA ", "").split(" ")[0], "block": gas[1], "what": WHAT[gas[1]], "flow": gas[3],
                "gas": gas[4], "particles": gas[5], "cells": gas[6], "per_cell": gas[7], "cost": gas[8], "stride": gas[9],
                "method": kind[0], "step": kind[1],
                "rounds_wait": ("yes" if kind[2] else "no") if in_parts and not kind[0].startswith("bird") else "",
                "seconds_for_a_unit_of_time": whole,
                "over_batches": over("bird-batches", 0, whole), "over_a_thread_to_a_cell": over("bird-cells", 0, whole),
                "error_of_over_batches": of_the_error("bird-batches"), "error_of_over_a_thread_to_a_cell": of_the_error("bird-cells"),
                "collisions_over_batches": over("bird-batches", 1, alone),
                "collisions_over_a_thread_to_a_cell": over("bird-cells", 1, alone),
                "spread": mean([spread(r) for r in some]), "runs": len(some),
                "way": some[0].get("way", some[0].get("way_of_the_batches", "")),
                "collisions_each_step": mean([r.get("collisions_per_step") for r in some]),
            })
    return rows


def said(value, form):
    return "" if value is None else form % value


def write(rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "speeds.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "%.6g" % v if isinstance(v, float) else ("" if v is None else v) for k, v in row.items()})
    with open(os.path.join(OUT, "speeds.md"), "w") as f:
        f.write("# Every speed measured on a graphics processor\n\nWritten by `paper/speeds.py` from the files under `results/gpu`. "
                "The two columns \"over\" say how many times faster a method is than Bird's scheme made in batches, at the best of the "
                "steps that were timed, and than Bird's scheme with one thread to a cell.\n")
        last = None
        for row in rows:
            gas = (row["card"], row["block"], row["flow"], row["gas"], row["particles"], row["cells"], row["cost"], row["stride"])
            if gas[:2] != (last or (None, None))[:2]:
                f.write("\n## %s: %s (%s)\n" % (row["block"], row["what"], row["card"]))
            if gas != last:
                f.write("\n%s, %s: %.3g particles in %d cell%s of %d%s%s\n\n" % (
                    row["flow"], row["gas"], row["particles"], row["cells"], "" if row["cells"] == 1 else "s", row["per_cell"],
                    ", a collision of %d turns" % row["cost"] if row["cost"] > 1 else "",
                    ", strides of %s" % row["stride"] if row["stride"] else ""))
                f.write("| Method | Step | Seconds | Over batches | Over a thread to a cell | Collisions alone, over batches | Spread |\n|---|---|---|---|---|---|---|\n")
            last = gas
            f.write("| %s%s | %.3g | %.4g | %s | %s | %s | %s |\n" % (
                name_of(row["method"]), {"yes": ", its rounds wait", "no": ", no round waits", "": ""}[row["rounds_wait"]],
                row["step"], row["seconds_for_a_unit_of_time"],
                said(row["over_batches"], "%.2f") + said(row["error_of_over_batches"], " ± %.2f"),
                said(row["over_a_thread_to_a_cell"], "%.2f") + said(row["error_of_over_a_thread_to_a_cell"], " ± %.2f"), said(row["collisions_over_batches"], "%.2f"),
                said(None if row["spread"] is None else 100.0 * row["spread"], "%.1f%%")))


if __name__ == "__main__":
    rows = table(read())
    write(rows)
    print("%d rows" % len(rows))
    for name in ("hdsmc-3", "hdsmc-2", "hdsmc-3-6", "hdsmc-2-5", "nanbu-3"):
        for key in ("over_batches", "over_a_thread_to_a_cell", "collisions_over_batches"):
            some = sorted((r for r in rows if r["method"] == name and r[key] is not None), key=lambda r: -r[key])
            if not some:
                continue
            print("%-10s %-26s from %.2f to %.2f in %d settings; level or faster in %d" % (
                name, key, some[-1][key], some[0][key], len(some), sum(r[key] >= 1.0 for r in some)))
            for r in some[:5]:
                print("     %8.2f  %-4s %-9s %-34s N %.0e in %d cells, cost %d, step %s %s" % (
                    r[key], r["card"], r["block"], r["gas"][:34], r["particles"], r["cells"], r["cost"], r["step"], r["rounds_wait"]))
