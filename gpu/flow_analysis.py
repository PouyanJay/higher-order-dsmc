"""The tables of the experiment on a flow, from what the runs gave.

    python3 gpu/flow_analysis.py results/gpu/flow-H100-*.json results/gpu/flow-B200-*.json

Prints, card by card and block by block: the time of a whole step of each
contestant and of its two parts, how many times faster it is than the
faster of the two ways of running Bird's scheme, the viscosity that each
gave the shear wave and the sheared gas beside what its step is to give,
and the momentum that the wall set in motion gave the gas beside the
closed form.
"""

import json
import math
import sys

ORDER = (
    "bird-cells", "bird-batches", "nanbu", "nanbu-3", "nanbu-6", "nanbu-16", "hdsmc-2", "hdsmc-2-5",
    "hdsmc-2-6", "hdsmc-3", "hdsmc-3-6",
)


def read(paths):
    runs = []
    checks = []
    for path in paths:
        with open(path) as f:
            out = json.load(f)
        runs.extend(out["runs"])
        checks.append((out["label"], len(out["checks"]), out["checks_failed"], out["card"], out["seconds"]))
    return runs, checks


def gas_of(run):
    return "N %.0e, cells of %-8d step %.1f%s" % (
        run["particles"], run["per_cell"], 0.5 if run.get("long_step") else run["zeta"],
        ", cost %d" % run["cost"] if run["cost"] > 1 else "",
    )


def rows(runs):
    """The runs gas by gas, in the order of the matrix."""
    gases = {}
    for run in sorted(runs, key=lambda r: r["id"]):
        gases.setdefault(gas_of(run), {})[run["contestant"]] = run
    return gases


def faster_bird(of_the_gas, key):
    birds = [of_the_gas[name][key] for name in ("bird-cells", "bird-batches") if name in of_the_gas]
    return min(birds) if birds else None


def table(title, runs, cell):
    print("\n" + title)
    names = [name for name in ORDER if any(run["contestant"] == name for run in runs)]
    print("  %-44s" % "" + "".join("%14s" % name for name in names))
    for gas, of_the_gas in rows(runs).items():
        line = "  %-44s" % gas
        for name in names:
            run = of_the_gas.get(name)
            line += "%14s" % (cell(run, of_the_gas) if run else "")
        print(line)


def timings(block, runs):
    def ms(run, _):
        return "%.4g%s" % (1e3 * run["seconds_per_step"], "*" if "timed_on_a_part" in run else "")

    def times(run, of_the_gas):
        return "%.2f" % (faster_bird(of_the_gas, "seconds_per_step") / run["seconds_per_step"])

    def collisions(run, of_the_gas):
        return "%.2f" % (faster_bird(of_the_gas, "seconds_of_the_collisions") / run["seconds_of_the_collisions"])

    def share(run, _):
        return "%.0f%%" % (100.0 * run["seconds_of_the_collisions"] / run["seconds_per_step"])

    def way(run, _):
        text = run.get("way", "")
        if text.startswith("sift"):
            sift, blind, gather = [part.split(" ")[-1] for part in text.split(", ")]
            text = ("sift" if sift == "True" else "all") + "/" + blind + ("/g" if gather == "True" else "")
        return text

    def counted(run, _):
        return "%.2g" % run["counted_in_a_thousand"] if "counted_in_a_thousand" in run else ""

    def over_a_time(run, of_the_gas):
        birds = [of_the_gas[name] for name in ("bird-cells", "bird-batches") if name in of_the_gas]
        bird = min(bird["seconds_per_step"] / bird["zeta"] for bird in birds)
        return "%.2f" % (bird / (run["seconds_per_step"] / run["zeta"]))

    table(block + ": milliseconds for a whole step (* the collisions timed on a part of their pairs)", runs, ms)
    table(block + ": times faster than the faster Bird, a whole step", runs, times)
    if any(run["zeta"] != other["zeta"] for run in runs for other in runs if gas_of(run) == gas_of(other)):
        table(block + ": times faster than the faster Bird over a unit of the time of the flow (at the step 0.5 the third order takes steps of 0.4)", runs, over_a_time)
    table(block + ": times faster than the faster Bird, the collisions alone", runs, collisions)
    table(block + ": the share of the collisions in a step", runs, share)
    table(block + ": the way that was the fastest", runs, way)
    table(block + ": collisions never made or over the longest step, in a thousand", runs, counted)


def mean_and_error(values):
    n = len(values)
    mean = sum(values) / n
    if n < 2:
        return mean, float("nan")
    return mean, math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1) / n)


def waves(runs):
    print("\nF5: the shear wave. The viscosity over that of the theory (what the step is to give), and the seconds to the end")
    by = {}
    for run in runs:
        by.setdefault((run["zeta"], run["contestant"]), []).append(run)
    for (zeta, name), some in sorted(by.items(), key=lambda item: (item[0][0], ORDER.index(item[0][1]))):
        mean, error = mean_and_error([run["viscosity"] for run in some])
        seconds, _ = mean_and_error([run["seconds_to_the_end"] for run in some])
        print(
            "  step %.1f  %-13s %.5f +- %.5f (%.5f)  off by %+.2f%% of the theory's, %+.1f errors from its step;  %7.2f s, %d runs, %s"
            % (
                zeta, name, mean, error, some[0]["by_its_step"], 100.0 * (mean - 1.0),
                (mean - some[0]["by_its_step"]) / error if error == error and error > 0 else float("nan"),
                seconds, len(some), some[0].get("way", ""),
            )
        )


def walls(runs):
    print("\nF4: the wall set in motion. The momentum given to the gas over the closed form at the times 25, 50 and 100 (what the step is to give), and the seconds to the time 100")
    for gas, of_the_gas in rows(runs).items():
        print("  " + gas)
        bird = faster_bird(of_the_gas, "seconds_to_the_end")
        for name in ORDER:
            run = of_the_gas.get(name)
            if not run:
                continue
            looks = "  ".join("%.4f (%.4f)" % (look["momentum_over_the_closed_form"], look["by_its_step"]) for look in run["looks"])
            print(
                "    %-13s at the step %.1f  %s  %8.2f s  %5.2f times the faster Bird  %s"
                % (name, run["zeta"], looks, run["seconds_to_the_end"], bird / run["seconds_to_the_end"] if bird else float("nan"), run.get("way", ""))
            )


def viscosities(runs):
    print("\nV: the sheared gas, settled. The viscosity over that of the theory (what the step is to give)")
    for run in sorted(runs, key=lambda r: (r["flow"], ORDER.index(r["contestant"]))):
        print("  %-28s %-13s %.5f (%.5f), off by %+.2f%% of what its step is to give, %d looks, %.2g collisions in a thousand counted" % (
            "walls at 0.3 and -0.3" if run["flow"] == "shear" else "walls at 0.15 and -0.15", run["contestant"],
            run["viscosity"], run["by_its_step"], 100.0 * (run["viscosity"] / run["by_its_step"] - 1.0), run["looks"],
            run["counted_in_a_thousand"]))


if __name__ == "__main__":
    every, checks = read(sys.argv[1:])
    for label, count, failed, card, seconds in checks:
        print("%-24s %d checks, %d failed, %.0f s on %s" % (label, count, failed, seconds, card))
    # A card is known by its name and its memory: the cards of one kind do
    # not all have the same driver.
    def card_of(run):
        return ",".join(run["card"].split(",")[:2])

    for card in sorted({card_of(run) for run in every}):
        print("\n==== " + card)
        of_the_card = [run for run in every if card_of(run) == card]
        for block in sorted({run["block"] for run in of_the_card}):
            runs = [run for run in of_the_card if run["block"] == block]
            if runs[0]["what"] == "timing":
                timings(block, runs)
            elif runs[0]["what"] == "wave":
                waves(runs)
            elif runs[0]["what"] == "wall":
                walls(runs)
            else:
                viscosities(runs)
