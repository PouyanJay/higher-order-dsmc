"""The runs of the block M4 (a turning that starts cold), held against each
other without a fit.

    python gpu/molecule_curves.py

A run gives the time in which the turning nears the flight from a straight
line fitted to the logarithm of the difference of the two temperatures,
from nine tenths of it down to one tenth. In the tail the difference is
small and its logarithm noisy, and two runs whose curves are the same to
the scatter of a million molecules can so be given times that are one in a
hundred apart. This program reads the kept looks of the runs instead: when
the difference has first fallen to a half, to 1/e and to a fifth of what it
was (on a line between two looks), and how far the curve of a scheme of
H-DSMC is from that of Bird's scheme at the same looks.
"""

import glob
import json
import math
import os

FOLDER = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "gpu")


def the_runs():
    runs = {}
    for name in sorted(glob.glob(os.path.join(FOLDER, "molecules-*.json"))):
        with open(name) as f:
            for run in json.load(f).get("runs", []):
                if run["block"] == "M4":
                    runs[run["id"]] = run
    return [runs[k] for k in sorted(runs, key=lambda k: int(k[3:]))]


def falls_to(looks, part):
    """When the difference has first fallen to `part` of what it was."""
    first = looks[0][1] - looks[0][2]
    before = None
    for time, flight, turning in (look[:3] for look in looks):
        now = (flight - turning) / first
        if now <= part and before:
            return before[0] + (time - before[0]) * (before[1] - part) / (before[1] - now)
        before = (time, now)
    return float("nan")


def apart(one, other):
    """The root mean square and the largest distance of two curves of the
    difference, which are looked at at the same times."""
    if [look[0] for look in one] != [look[0] for look in other]:
        raise ValueError("the two runs were not looked at at the same times")
    gaps = [(a[1] - a[2]) - (b[1] - b[2]) for a, b in zip(one, other)]
    return math.sqrt(sum(gap * gap for gap in gaps) / len(gaps)), max(abs(gap) for gap in gaps)


def main():
    runs = the_runs()
    birds = {(run["gas"], run["kelvin"]): run for run in runs if run["contestant"] == "bird-batches"}
    print("%-7s %-15s %6s %-13s %8s %8s %8s %8s   %s" % ("run", "gas", "kelvin", "scheme", "fitted", "to 1/2", "to 1/e", "to 1/5", "from Bird: to 1/e, rms, largest"))
    for run in runs:
        looks, bird = run["looks"], birds.get((run["gas"], run["kelvin"]))
        line = "%-7s %-15s %6g %-13s %8.4f" % (run["id"], run["gas"], run["kelvin"], run["contestant"], run["time_of_the_turning"])
        line += "".join(" %8.4f" % falls_to(looks, part) for part in (0.5, math.exp(-1.0), 0.2))
        if bird and bird is not run:
            ratio = falls_to(looks, math.exp(-1.0)) / falls_to(bird["looks"], math.exp(-1.0))
            line += "   %+.2f%%, %.5f, %.5f" % ((100.0 * (ratio - 1.0),) + apart(looks, bird["looks"]))
        print(line)


if __name__ == "__main__":
    main()
