"""The tables of the runs of a gas whose collisions are followed along
their path (path_matrix.py).

    python3 gpu/path_analysis.py results/gpu/path-H100-*.json

A run of a file that is given later takes the place of the same run of an
earlier file.

Prints, block by block and for each of the two ways of taking a path: the
time of a whole step of each contestant, the way of making its collisions
that was the fastest, and how many times faster the step is than the
faster of the two ways of running Bird's scheme; for the steps of unequal
length, the seconds of the card for a unit of the time of the gas; and for
the shear wave, the viscosity that each contestant gave the gas over the
theory's. Then the same for a step of H-DSMC made in parts, with its
rounds waiting for their slowest pair and not.
"""

import sys

from flow_analysis import ORDER, mean_and_error, read

SHORT = {
    "sift True, blind 0, gather True": "gathered", "sift True, blind 0, gather the tested": "tested",
    "sift True, blind 0, gather False": "sifted", "sift False, blind 0, gather False": "plain",
    "sift True, blind 4, gather False": "blind 4", "sift True, blind 8, gather False": "blind 8",
    "sift False, blind 8, gather False": "blind 8, plain",
}


def latest(runs):
    out = {}
    for run in runs:
        out[(run["id"], run["seed"])] = run
    return [out[key] for key in sorted(out)]


def of_one_gas(run):
    return "N %.0e, cells of %-6d step %.1f%s" % (
        run["particles"], run["per_cell"], run["zeta"],
        ", stride %.4f" % run["stride"] if "stride" in run else "",
    )


def timings(title, runs, per_time=False):
    """One line for each gas: the milliseconds of a step of each
    contestant (or, `per_time`, the seconds of the card for a unit of the
    time of the gas), with the way of its collisions; then how many times
    faster than the faster Bird each is."""
    print("\n" + title)
    for path in sorted({run["gas_of_the_flow"] for run in runs}):
        some = [run for run in runs if run["gas_of_the_flow"] == path and "stopped" not in run]
        print("  %s" % path)
        gases = {}
        for run in sorted(some, key=lambda r: r["id"]):
            key = of_one_gas(run) if not per_time else "N %.0e, cells of %-6d" % (run["particles"], run["per_cell"])
            gases.setdefault(key, []).append(run)
        for gas, of_the_gas in gases.items():
            def cost(run):
                return run["seconds_per_step"] / run["time_step"] if per_time else 1e3 * run["seconds_per_step"]

            birds = [cost(run) for run in of_the_gas if run["contestant"].startswith("bird")]
            print("    %s" % gas)
            for run in sorted(of_the_gas, key=lambda r: (ORDER.index(r["contestant"]), r["zeta"])):
                way = run.get("way", "one thread to a cell")
                print(
                    "      %-13s%s %10.4g %s  %5.2f times the faster Bird   %-14s %s%s  collisions %2.0f%% of the step"
                    % (
                        run["contestant"], " step %.1f" % run["zeta"] if per_time else "", cost(run),
                        "s for a unit of time" if per_time else "ms a step", min(birds) / cost(run),
                        SHORT.get(way, way), "%d batches" % run["batches"] if "batches" in run else "",
                        ", a part of a step timed" if "timed_on_a_part" in run else "",
                        100.0 * run["seconds_of_the_collisions"] / run["seconds_per_step"],
                    )
                )


def in_parts(runs):
    """P6: for each gas, the seconds of the card for a unit of the time of
    the gas, of Bird's scheme at its steps and of each order with its step
    made in parts, its rounds waiting for their slowest pair or not; and
    how many times faster each is than Bird's scheme in batches at the
    best of its steps, and than Bird's scheme with a thread to a cell."""
    print("\nP6: a step made in parts, and rounds that do not wait. Seconds of the card for a unit of the time of the gas")
    gases = {}
    for run in sorted(runs, key=lambda r: r["id"]):
        if "stopped" in run:
            print("  stopped: %s %s %s" % (run["id"], run["contestant"], run["stopped"]))
            continue
        gases.setdefault("N %.0e, cells of %-6d" % (run["particles"], run["per_cell"]), []).append(run)
    for gas, of_the_gas in gases.items():
        cost = lambda run: run["seconds_per_step"] / run["time_step"]
        batches = [cost(run) for run in of_the_gas if run["contestant"] == "bird-batches"]
        cells = [cost(run) for run in of_the_gas if run["contestant"] == "bird-cells"]
        print("    %s" % gas)
        key = lambda r: (ORDER.index(r["contestant"]), r["zeta"], not r.get("waited", False))
        for run in sorted(of_the_gas, key=key):
            way = run.get("way", "one thread to a cell")
            bird = run["contestant"].startswith("bird")
            said = "" if bird else ("its rounds wait  " if run.get("waited") else "no round waits  ")
            carried = ""
            if "carried_in_all" in run and run.get("steps_of_a_set"):
                steps = run["steps_before"] + 3 * run["steps_of_a_set"]
                carried = ", %.2f%% of its pairs carried" % (100.0 * run["carried_in_all"] / max(run["collisions_per_step"] * steps, 1.0))
            print(
                "      %-13s step %.1f %s%9.4g s  %5.2f times Bird in batches%s   %-14s %s%s collisions %2.0f%% of the step%s"
                % (
                    run["contestant"], run["zeta"], said, cost(run), min(batches) / cost(run),
                    "  %5.2f times a thread to a cell" % (min(cells) / cost(run)) if cells else "",
                    SHORT.get(way, way), "%d batches " % run["batches"] if "batches" in run else "",
                    ", a part of a step timed" if "timed_on_a_part" in run else "",
                    100.0 * run["seconds_of_the_collisions"] / run["seconds_per_step"], carried,
                )
            )


def waves(runs, title="P5: the shear wave to its end. The viscosity over the theory's"):
    print("\n" + title)
    gases = {}
    for run in sorted(runs, key=lambda r: r["id"]):
        if "stopped" in run:
            print("  stopped: %s %s" % (run["id"], run["stopped"]))
            continue
        key = (run["gas_of_the_flow"], run["particles"], run["contestant"], run["zeta"])
        gases.setdefault(key, []).append(run)
    for (path, particles, name, zeta), some in gases.items():
        mean, error = mean_and_error([run["viscosity"] for run in some])
        seconds = mean_and_error([run["seconds_to_the_end"] for run in some])[0]
        print(
            "  %-40s N %.0e  %-13s step %.1f  %.5f%s  (%.5f by its step)  %6d steps, %7.1f s to the end, %d run%s  %s"
            % (
                path, particles, name, zeta, mean, " +- %.5f" % error if error == error else "          ",
                some[0]["by_its_step"], some[0]["steps"], seconds, len(some), "" if len(some) == 1 else "s",
                SHORT.get(some[0].get("way", ""), some[0].get("way", "")),
            )
        )


def main(paths):
    runs, checks = read(paths)
    for label, count, failed, card, seconds in checks:
        print("%s: %d checks, %d failed, on %s, %.0f s" % (label, count, failed, card, seconds))
    runs = latest(runs)
    stopped = [run for run in runs if "stopped" in run]
    for run in stopped:
        print("stopped: %s %s %s" % (run["id"], run["contestant"], run["stopped"]))
    of = lambda block: [run for run in runs if run["block"] == block]
    timings("P1: the size of the gas, in cells of 500 particles", of("P1"))
    timings("P2: the size of a cell", of("P2"))
    timings(
        "P3: the length of a step. Seconds of the card for a unit of the time of the gas",
        of("P3") + [run for run in of("P1") + of("P2") if any(
            (run["particles"], run["per_cell"]) == (other["particles"], other["per_cell"]) for other in of("P3"))],
        per_time=True,
    )
    timings("P4: a stride a quarter as long", of("P4"))
    waves(of("P5"))
    if of("P6"):
        in_parts(of("P6"))
    if of("P7"):
        waves(of("P7"), "P7: the shear wave to its end, with a step made in parts. The viscosity over the theory's")


if __name__ == "__main__":
    main(sys.argv[1:])
