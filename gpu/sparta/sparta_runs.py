"""The flows of this folder run by SPARTA, the DSMC code of Sandia, to hold
our own against a code that others wrote.

Two things are asked of it. Argon at Mach 10 past a cylinder (in.cylinder)
says whether the drag and the heating that ours gives are those of another
code in the same flow. The sheared gas (in.sheared) says how long a step of
Bird's scheme takes on the same card, one thread to a cell, in a code that
is in wide use.

`cylinder` and `sheared` give the variables of an input. `made` runs it and
gives back what was measured.
"""

import glob
import math
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import stream  # noqa: E402

RADIUS = 0.5 * stream.DIAMETER
# How far the gas is followed, in radii: before the centre, behind it and
# above the axis.
BOX = {0.25: (7.0, 8.0, 9.0), 0.05: (3.0, 5.7, 6.0), 0.01: (2.2, 5.2, 5.5)}


def cylinder(label, particles, finer=1.0, fine=1.0, levels=6, coarse=1000, settle=60.0, time=100.0, timed=400,
             reorder=10, partners="subcell", seed=1, wider=1.0, segments=360, longer=1.0):
    """The flow that the thesis gives this label. `particles` is how many
    the undisturbed stream has in the box, `finer` divides the first cells,
    and the settling and the time that is added up are in the units of the
    solver, as in stream_matrix.py."""
    density, _, _ = stream.PUBLISHED[label]
    units = stream.Units(density)
    front, rear, above = (wider * x * RADIUS for x in BOX[label])
    # The first cells are a mean free path of the stream wide, or so many
    # to a radius where that is long.
    path = 1.596 * units.length
    cell = min(path, RADIUS / 8.0) / finer
    dt = stream.LAID_OUT[label]["time_step"] * longer * units.length / units.speed
    steps = lambda units_of_time: int(round(units_of_time / (stream.LAID_OUT[label]["time_step"] * longer)))
    return {
        "input": "in.cylinder", "label": label, "started": particles, "segments": segments,
        "variables": {
            "seed": 12345 + 7919 * seed, "density": density, "real": density * (front + rear) * above / particles,
            "x0": -front, "x1": rear, "y1": above, "nx": int(round((front + rear) / cell)), "ny": int(round(above / cell)),
            "dt": dt, "coarse": coarse, "settle": steps(settle), "stretch": steps(time) // 10, "fine": fine, "levels": levels,
            "timed": timed, "every": 1000, "reorder": reorder, "partners": partners,
        },
    }


def sheared(particles, per_cell, zeta=0.3, reorder=10, optmove="yes", warm=100, timed=200, seed=1):
    rows = int(round(particles / (200.0 * per_cell)))
    return {
        "input": "in.sheared", "started": particles, "per_cell": per_cell,
        "variables": {
            "seed": 12345 + 7919 * seed, "rows": rows, "real": 40.0 * 0.2 * rows / particles, "dt": zeta,
            "reorder": reorder, "optmove": optmove, "warm": warm, "timed": timed,
        },
    }


def write_the_circle(path, segments):
    """The upper half, from the front to the rear."""
    with open(path, "w") as f:
        f.write("# half of a circle\n\n%d points\n%d lines\n\nPoints\n\n" % (segments + 1, segments))
        for k in range(segments + 1):
            angle = math.pi * (1.0 - k / segments)
            y = 0.0 if k in (0, segments) else RADIUS * math.sin(angle)
            f.write("%d %.17g %.17g\n" % (k + 1, RADIUS * math.cos(angle), y))
        f.write("\nLines\n\n")
        for k in range(segments):
            f.write("%d %d %d\n" % (k + 1, k + 1, k + 2))


def made(run, program, options=(), folder="/tmp/sparta", say=print, environment=None):
    shutil.rmtree(folder, ignore_errors=True)
    os.makedirs(folder)
    for name in os.listdir(HERE):
        if name.startswith("in.") or name.endswith((".species", ".vss")):
            shutil.copy(os.path.join(HERE, name), folder)
    if "segments" in run:
        write_the_circle(os.path.join(folder, "circle.surf"), run["segments"])
    command = list(program) + ["-in", run["input"], "-log", "log.txt"] + list(options)
    for name, value in run["variables"].items():
        command += ["-var", name, ("%.15g" % value) if isinstance(value, float) else str(value)]
    began = time.time()
    ran = subprocess.Popen(
        command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, **(environment or {})),
    )
    tail = []
    for line in ran.stdout:
        tail = (tail + [line.rstrip()])[-60:]
        if say and re.match(r"\s*\d+\s+[\d.e+-]+\s+\d+", line):
            say("   " + line.rstrip())
    ran.wait()
    if ran.returncode:
        raise RuntimeError("SPARTA stopped:\n" + "\n".join(tail[-25:]))
    with open(os.path.join(folder, "log.txt")) as f:
        log = f.read()
    out = dict(run, seconds_in_all=time.time() - began, command=" ".join(command))
    out.update(read_the_log(log))
    if run["input"] == "in.cylinder":
        out.update(read_the_wall(run, folder))
    return out


def read_the_log(log):
    """The last run of a log: its time, what each part of it took, and the
    particles and the collisions at its end."""
    loops = re.findall(r"Loop time of ([\d.e+-]+) on \d+ procs? for (\d+) steps with (\d+) particles", log)
    seconds, steps, particles = float(loops[-1][0]), int(loops[-1][1]), int(loops[-1][2])
    last = log[log.rindex("Loop time of"):]
    parts = {name.strip(): float(average) / steps for name, average in re.findall(
        r"^(\w+)\s*\|\s*[\d.e+-]+\s*\|\s*([\d.e+-]+)\s*\|", last, re.M)}
    out = {"seconds_per_step": seconds / steps, "timed_steps": steps, "particles": particles, "seconds_of_the_parts": parts}
    for name, key in (("Collide attempts", "attempts"), ("Collide occurs", "collisions"), ("Cell-touches/particle/step", "cells_touched")):
        found = re.search(re.escape(name) + r"\s*[=:]?\s*([\d.e+-]+)", last)
        if found:
            out[key] = float(found.group(1)) / (1 if key == "cells_touched" else steps)
    cells = re.findall(r"^\s*(\d+) (?:grid )?cells|(\d+) = # of", log, re.M)
    table = [line.split() for line in log.splitlines() if re.match(r"\s*\d+\s+[\d.]+(e[+-]\d+)?\s+\d+\s+\d+", line)]
    if table:
        out["last_line"] = [float(x) for x in table[-1]]
    out["version"] = re.search(r"SPARTA \(([^)]*)\)", log).group(1)
    return out


def read_the_wall(run, folder):
    density, drag, heat = stream.PUBLISHED[run["label"]]
    pressure = 0.5 * density * stream.MASS * stream.SPEED**2
    stretches = []
    for path in glob.glob(os.path.join(folder, "wall.*.txt")):
        step = int(path.split(".")[-2])
        with open(path) as f:
            lines = f.read().split("ITEM: SURFS")[1].splitlines()[1:]
        rows = sorted([float(x) for x in line.split()] for line in lines)
        if step and any(row[5] for row in rows):
            stretches.append((step, rows))
    stretches = [rows for _, rows in sorted(stretches)]

    def mean_and_error(values):
        mean = sum(values) / len(values)
        return mean, math.sqrt(sum((v - mean) ** 2 for v in values) / (len(values) - 1) / len(values))

    each = 180.0 / run["segments"]
    front = int(round(1.0 / each))
    drags = [2.0 * sum(row[11] for row in rows) / drag for rows in stretches]
    heats = [sum(row[10] for row in rows[:front]) / front / heat for rows in stretches]
    wall = []
    for k in range(run["segments"]):
        of = [rows[k] for rows in stretches]
        mean = lambda column: sum(row[column] for row in of) / len(of)
        wall.append([
            (k + 0.5) * each, mean(7) / pressure, math.hypot(mean(8), mean(9)) / pressure, mean(10) / (pressure * stream.SPEED),
        ])
    out = {"stretches": len(stretches), "wall": [[round(x, 6) for x in row] for row in wall]}
    out["drag_over_the_published"], out["error_of_the_drag"] = mean_and_error(drags)
    out["heat_over_the_published"], out["error_of_the_heat"] = mean_and_error(heats)
    return out
