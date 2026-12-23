"""The shock waves of the card (results/gpu/shock*.json) and those that
were measured (literature/data), for the figures."""

import csv
import os

import numpy as np

import stored
from style import HERE

FOUND = os.path.join(HERE, "literature", "data")
RUNS = ("shock-H100-*.json", "shock-argon-H100-*.json", "shock-own-H100-2e+07-*.json")


def measured(name):
    with open(os.path.join(FOUND, name + ".csv")) as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def waves(*patterns):
    """The waves by (gas, the order or Bird, Mach number, step)."""
    out = {}
    for run in stored.card(*(patterns or RUNS)):
        if run["what"] == "shock":
            words = run["contestant"].split("-")
            name = run["contestant"] if words[0] == "bird" else "nanbu" if words[0] == "nanbu" else "-".join(words[:2])
            out.setdefault((run["gas"], name, run["mach"], run["zeta"]), []).append(run)
    return out


def along_the_mach_numbers(every, gas, name, zeta, key):
    """(Mach number, mean, its error) of a method in a gas."""
    out = []
    for (g, n, mach, z), runs in sorted(every.items()):
        if (g, n, z) == (gas, name, zeta):
            out.append((mach,) + stored.mean_and_error([r[key] for r in runs]))
    return out


def profile(runs, column, at):
    """A column of the profile at the places `at`, in mean free paths from
    the middle of the density, the mean of the runs."""
    out = []
    for run in runs:
        rows = np.array(run["profile"])
        names = run["profile_of"]
        density = (rows[:, 1] - 1.0) / (run_behind(run) - 1.0)
        middle = np.interp(0.5, smoothed(density[(rows[:, 0] > -4) & (rows[:, 0] < 4)]), rows[(rows[:, 0] > -4) & (rows[:, 0] < 4), 0])
        out.append(np.interp(at, rows[:, 0] - middle, rows[:, names.index(column)], left=np.nan, right=np.nan))
    return np.nanmean(np.array(out), axis=0)


def distance(runs, mach):
    """The root of the mean square of what lies between the density of the
    runs and Alsmeyer's points, both with their middle at nothing."""
    rows = measured("argon_shock_profiles_alsmeyer1976")
    points = sorted((float(r["x_over_lambda1"]), float(r["rho_normalised"])) for r in rows if float(r["mach"]) == mach and r["source"] == "A")
    x, y = np.array(points).T
    x = x - np.interp(0.5, y, x)
    apart = (profile(runs, "density", x) - 1.0) / (run_behind(runs[0]) - 1.0) - y
    return float(np.sqrt(np.nanmean(apart**2)))


def smoothed(values):
    return np.maximum.accumulate(np.convolve(np.pad(values, 1, mode="edge"), np.ones(3) / 3.0, mode="valid"))


def run_behind(run):
    """The density behind the wave over that ahead, by its laws."""
    m = run["mach"] ** 2
    return 4.0 * m / (m + 3.0)


def warmed(run):
    m = run["mach"] ** 2
    return (5.0 * m - 1.0) * (m + 3.0) / (16.0 * m)
