"""The tables of the experiment, from what the runs gave.

    python3 gpu/analysis.py results/gpu/final-H100-*.json results/gpu/final-B200-*.json

Prints, card by card and block by block, the time of a step of each
contestant, how many times faster it is than the faster of the two ways of
running Bird's scheme, and the error of the stress that Eq. (34) of the
article gives it at two mean collision times. For block D, where the error
is measured, it prints the error that was found beside that of Eq. (34),
and the time each contestant took to reach the time.
"""

import json
import math
import sys

from layout import left_by_a_step

ORDER = (
    "bird-cells", "bird-batches", "nanbu", "nanbu-16", "nanbu-160", "hdsmc-2", "hdsmc-3", "hdsmc-4",
    "hdsmc-5",
)
THE_TIME = 2.0


def read(paths):
    runs = []
    for path in paths:
        with open(path) as f:
            runs.extend(json.load(f)["runs"])
    return runs


def error_at_the_time(name, zeta):
    """The error of the stress at the time, against what is left of it, by
    Eq. (34). Bird's scheme has none."""
    if name.startswith("bird"):
        return 0.0
    if name.startswith("nanbu"):
        order, parts = 1, int(name[6:] or 1)
    else:
        order, parts = int(name[6:]), 1
    left = left_by_a_step(order, zeta / parts, 0.5) ** (THE_TIME / zeta * parts)
    return left / math.exp(-0.5 * THE_TIME) - 1.0


def table(title, runs, key, columns):
    """One row for each gas, one column for each contestant."""
    print("\n" + title)
    first = {}
    for run in sorted(runs, key=lambda r: (r["particles"], r["cells"], r["zeta"], r["cost"])):
        first.setdefault(key(run), None)
    gases = list(first)
    names = [name for name in ORDER if any(run["contestant"] == name for run in runs)]
    print("  %-36s" % columns + "".join("%13s" % name for name in names))
    for gas in gases:
        of_the_gas = {run["contestant"]: run for run in runs if key(run) == gas}
        line = "  %-36s" % (gas,)
        for name in names:
            run = of_the_gas.get(name)
            if run is None:
                line += "%13s" % "-"
            else:
                mark = "*" if "timed_on_a_part" in run else ""
                line += "%13s" % ("%.3g ms%s" % (1e3 * run["seconds_per_step"], mark))
        print(line)
        birds = [of_the_gas[name] for name in ("bird-cells", "bird-batches") if name in of_the_gas]
        if birds:
            bird = min(birds, key=lambda run: run["seconds_per_step"])
            line = "  %-36s" % "   times faster than the best Bird"
            for name in names:
                run = of_the_gas.get(name)
                line += "%13s" % ("%.2f" % (bird["seconds_per_step"] / run["seconds_per_step"]) if run else "-")
            print(line)
            line = "  %-36s" % "   the same, with the host's part"
            for name in names:
                run = of_the_gas.get(name)
                if run and "host_seconds_per_step" in run:
                    with_the_host = run["seconds_per_step"] + run["host_seconds_per_step"]
                    line += "%13s" % ("%.2f" % ((bird["seconds_per_step"] + bird.get("host_seconds_per_step", 0.0)) / with_the_host))
                else:
                    line += "%13s" % "-"
            print(line)
        zeta = next(iter(of_the_gas.values()))["zeta"]
        line = "  %-36s" % "   error of the stress, Eq. (34)"
        for name in names:
            line += "%13s" % ("%.1e" % abs(error_at_the_time(name, zeta)) if name in of_the_gas else "-")
        print(line)
    print("  (* a part of a step was timed, and scaled to the whole)")


def accuracy(runs):
    of_d = [run for run in runs if run["block"] == "D"]
    if not of_d:
        return
    print("\nD, accuracy: one cell of a billion particles, taken to two mean collision times")
    print(
        "  %-13s %8s %6s %12s %10s %12s %7s %10s %12s"
        % ("contestant", "zeta", "steps", "error found", "+ or -", "Eq. (34)", "seeds", "seconds", "times faster")
    )
    bird = [run["seconds_to_the_time"] for run in of_d if run["contestant"] == "bird-batches"]
    bird = sum(bird) / len(bird) if bird else float("nan")
    kinds = sorted({(run["contestant"], run["steps"]) for run in of_d}, key=lambda k: (ORDER.index(k[0]), k[1]))
    for name, steps in kinds:
        same = [run for run in of_d if run["contestant"] == name and run["steps"] == steps]
        last = [run["measured"][-1] for run in same]
        exact = last[0]["boltzmann_leaves"][0]
        errors = [m["stress_left"] / exact - 1.0 for m in last]
        mean = sum(errors) / len(errors)
        # The scatter of the mean, from how the seeds differ.
        spread = math.sqrt(sum((e - mean) ** 2 for e in errors) / max(len(errors) - 1, 1) / len(errors))
        seconds = sum(run["seconds_to_the_time"] for run in same) / len(same)
        print(
            "  %-13s %8.4f %6d %+12.2e %10.1e %+12.2e %7d %10.3f %12.2f"
            % (name, same[0]["zeta"], steps, mean, spread, last[0]["scheme_leaves"][0] / exact - 1.0, len(last), seconds, bird / seconds)
        )


def ways(runs):
    print("\nHow Bird's batches were made, and the parts of a step")
    for run in sorted(runs, key=lambda r: r["id"]):
        if run["contestant"] == "bird-batches" and "parts" in run:
            print(
                "  %s N %.0e cells %-7d zeta %.1f cost %-5d %-36s %2d batches  %s"
                % (
                    run["id"], run["particles"], run["cells"], run["zeta"], run["cost"], run["way_of_the_batches"],
                    run.get("batches", 0), ", ".join("%s %.0f%%" % (k, 100 * v) for k, v in run["parts"].items()),
                )
            )


def main(paths):
    runs = read(paths)
    cards = sorted({run.get("card", "?").split(",")[0] for run in runs})
    for card in cards:
        on_the_card = [run for run in runs if run.get("card", "?").split(",")[0] == card]
        print("\n==== " + card + " ====")
        for block, title in (("A", "A, size: one cell, a cheap collision"), ("E", "E, the second card: one cell")):
            of_the_block = [run for run in on_the_card if run["block"] == block]
            if of_the_block:
                table(title, of_the_block, lambda r: "N %.0e, zeta %.1f, cost %d" % (r["particles"], r["zeta"], r["cost"]), "gas")
        of_the_block = [run for run in on_the_card if run["block"] == "B"]
        if of_the_block:
            table("B, layout: a hundred million particles, zeta 0.3", of_the_block, lambda r: "%8d cells of %d" % (r["cells"], r["particles"] // r["cells"]), "cells")
        of_the_block = [run for run in on_the_card if run["block"] == "C"]
        if of_the_block:
            table("C, cost: one cell, zeta 0.5", of_the_block, lambda r: "N %.0e, cost %5d" % (r["particles"], r["cost"]), "gas")
        accuracy(on_the_card)
        ways(on_the_card)


if __name__ == "__main__":
    main(sys.argv[1:])
