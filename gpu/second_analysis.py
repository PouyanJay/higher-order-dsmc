"""The tables of the second matrix of runs on a flow (second_matrix.py).

    python3 gpu/second_analysis.py results/gpu/second-H100-*.json results/gpu/second-B200-*.json results/gpu/second-after-*.json

The third round of the third order was changed after a first run of the
matrix (the build plan says why), and the runs of the third order were
made again: a run of a file that is given later takes the place of the
same run of an earlier file.

Prints, card by card and block by block: the time of a whole step of each
contestant in each gas and flow, and how many times faster it is than the
faster of the two ways of running Bird's scheme; and for the runs taken
to their end, what each contestant found beside what its step is to give
and what the solver's own test found.
"""

import sys

import flow_analysis
from flow_analysis import ORDER, mean_and_error, read, timings

FLOWS = {
    "shear": "the sheared gas", "wave": "the shear wave", "heat": "the heated gas",
    "beam": "the beam", "adrift": "two gases adrift", "mix": "two gases left to mix",
    "torque": "between two cylinders", "vortices": "the vortices", "spin": "the mixture spun up",
}


def gas_of(run):
    return "%s, %s, N %.0e, cells of %d" % (
        FLOWS[run["flow"]], run["gas_of_the_flow"], run["particles"], run["per_cell"])


flow_analysis.gas_of = gas_of


def by_the_gas(runs, key=lambda run: ()):
    """The runs that are of one gas, one size, one step and one of
    whatever else `key` gives, together, in the order of the matrix."""
    out = {}
    for run in sorted(runs, key=lambda r: r["id"]):
        out.setdefault((gas_of(run), run["zeta"]) + tuple(key(run)), []).append(run)
    return out


def _speed(some, of_the_gas):
    """How many times faster to the end than the faster Bird of the gas."""
    birds = [mean_and_error([r["seconds_to_the_end"] for r in runs])[0] for name, runs in of_the_gas.items() if name.startswith("bird")]
    mine = mean_and_error([r["seconds_to_the_end"] for r in some])[0]
    return "%5.2f times Bird in batches" % (min(birds) / mine) if birds else ""


def to_their_ends(title, runs, found="found", given="by_its_step", key=lambda run: (), more=lambda some: ""):
    print("\n" + title)
    for label, of_the_label in by_the_gas(runs, key).items():
        print("  %s, step %.1f%s" % (label[0], label[1], "".join(", %s" % part for part in label[2:])))
        of_the_gas = {}
        for run in of_the_label:
            of_the_gas.setdefault(run["contestant"], []).append(run)
        for name in ORDER:
            some = of_the_gas.get(name)
            if not some:
                continue
            mean, error = mean_and_error([run[found] for run in some])
            by = some[0][given] if isinstance(some[0][given], float) else some[0][given][4]
            seconds = mean_and_error([run["seconds_to_the_end"] for run in some])[0]
            print(
                "    %-13s %.5f%s  (%.5f by its step, off by %+.2f%%)  %8.1f s to the end, %s, %d run%s %s"
                % (
                    name, mean, " +- %.5f" % error if error == error else "", by, 100.0 * (mean / by - 1.0),
                    seconds, _speed(some, of_the_gas), len(some), "" if len(some) == 1 else "s", more(some),
                )
            )


def spun(runs):
    print("\nS: the mixture spun up. The time in which it turns with the wall and that in which its gases come apart (the solver: 68.6 and 170.5), and the gas at the wall in the end over its mean (by the law)")
    for label, of_the_label in by_the_gas(runs).items():
        print("  %s, step %.1f" % label)
        of_the_gas = {run["contestant"]: [run] for run in of_the_label}
        for name in ORDER:
            for run in of_the_gas.get(name, []):
                print(
                    "    %-13s spin-up %.3f, separation %.2f; argon %.4f (%.4f), helium %.4f (%.4f)  %8.1f s to the end, %s"
                    % (
                        name, run["found"], run["separation"], run["argon_at_the_wall"], run["argon_by_the_law"],
                        run["helium_at_the_wall"], run["helium_by_the_law"], run["seconds_to_the_end"],
                        _speed([run], of_the_gas),
                    )
                )


def vortices(runs):
    import cylinders
    import gases

    print("\nR: the vortices. The strength of the rings in the end over the speed of the cylinder, the torque over that of the flow without rings, and the rate at which the rings grew")
    for label, of_the_label in by_the_gas(runs).items():
        print("  %s, step %.1f, %d copies" % (label[0], label[1], of_the_label[0]["copies"]))
        for name in ORDER:
            some = sorted((run for run in of_the_label if run["contestant"] == name), key=lambda r: r["speed"])
            if not some:
                continue
            for run in some:
                print(
                    "    %-13s speed %.1f  strength %.5f +- %.5f (rings are seen from %.5f)  torque %.4f  growth %s in %d of %d copies, %d still growing  %8.1f s to the end"
                    % (
                        name, run["speed"], run["found"], run["error"], run["least"] / run["speed"], run["torque"],
                        "%.2e" % run["growth"] if run["growth"] else "none", run["copies_that_grew"],
                        run["copies"], run["still_growing"], run["seconds_to_the_end"],
                    )
                )
            critical = cylinders.critical_speed_of_the_runs(
                [run["speed"] for run in some], [run["strength"] for run in some], some[0]["least"])
            fluid = cylinders.Fluid.of(gases.variable_hard_spheres())
            wide = cylinders.kuhlthau()
            radii = (round(2.0 * wide[0], 2), round(2.0 * wide[1], 2))
            said = "%.4f" % critical if critical else "not found"
            print("    %-13s the critical speed: %s, against %.4f by the equations (the solver: 1.61 to 1.62)" % (
                name, said, cylinders.critical_speed(fluid, radii)))


if __name__ == "__main__":
    every, checks = read(sys.argv[1:])
    later = {}
    for run in every:
        if "stopped" not in run:
            later[(run["card"].split(",")[0], run["id"], run["seed"])] = run
    every = list(later.values())
    for label, count, failed, card, seconds in checks:
        print("%-28s %d checks, %d failed, %.0f s on %s" % (label, count, failed, seconds, card))

    def card_of(run):
        return ",".join(run["card"].split(",")[:2])

    for card in sorted({card_of(run) for run in every}):
        print("\n==== " + card)
        of_the_card = [run for run in every if card_of(run) == card]
        for block in sorted({run["block"] for run in of_the_card}):
            of_the_block = [run for run in of_the_card if run["block"] == block]
            for what in sorted({run["what"] for run in of_the_block}):
                runs = [run for run in of_the_block if run["what"] == what]
                if what == "timing":
                    timings(block, runs)
                elif what == "wave":
                    to_their_ends(block + ": the shear wave. The viscosity over that of the theory", runs, found="viscosity")
                elif what == "heat":
                    to_their_ends(block + ": the heated gas. The heat conduction over that of the theory (the solver finds 0.991 of what the step gives)", runs)
                elif what == "beam":
                    to_their_ends(block + ": the beam. What is left of it at 2.25 of its free paths (the law gives 0.1146)", runs, given="by_its_steps")
                elif what == "drift":
                    to_their_ends(block + ": argon adrift in helium. The rate at which the drift dies over the exact rate", runs)
                elif what == "mixing":
                    to_their_ends(block + ": two gases left to mix. The coefficient of diffusion over that of the theory", runs)
                elif what == "torque":
                    to_their_ends(
                        block + ": the torque between two cylinders, over that of a slow flow that sticks", runs,
                        key=lambda run: ("speed %.4f" % run["speed"],))
                elif what == "spin":
                    spun(runs)
                elif what == "vortices":
                    vortices(runs)
