"""The state of the matrix of molecules, written as a file for its status
page: for every block and gas, how many runs are done, running and not
started.

Nothing here is typed in by hand but the runs that are on a card at the
moment and a few sentences, which are in `notes.json` beside the page.
The runs in all are those of `molecule_matrix.py`. A run is done when a
file of `results/gpu/molecules-*.json` holds it with the same block,
contestant, gas and temperature; a run that the matrix makes several
times (seeds, rounds) is counted as often as files and seeds hold it.

    python3 gpu/molecule_status.py

writes `results/molecule-matrix/status.json`. It needs a Python with
numpy, as the matrix does."""

import collections
import glob
import json
import os
import time

import gases
import molecule_force
import molecule_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), "results", "gpu")
PAGE = os.path.join(os.path.dirname(HERE), "results", "molecule-matrix")

NAMES = {"nitrogen": "Nitrogen", "carbon-dioxide": "Carbon dioxide"}
# A gas whose constants are not in yet has no runs in the matrix. Its
# runs are counted with the made-up rotor in its place, which is given
# the blocks of carbon dioxide; none of them can be made.
STAND_IN = "made-up-rotors"
STAGES = (
    ("Stage 1: what a collision is", ("M1", "M2")),
    ("Stage 2: is the gas right", ("M3", "M4", "M5", "M6")),
    ("Stage 3: is it faster", ("M9", "M10", "M11", "M12")),
)
ASKS = {
    "M1": "One collision: what a path keeps and costs",
    "M2": "How long the paths are",
    "M3": "A gas at rest stays at rest (one million molecules)",
    "M4": "A turning that starts cold catches up",
    "M5": "Viscosity by a shear wave",
    "M6": "Shock wave in nitrogen, Mach 2.0 and 6.1",
    "M9": "Speed with 1 and 10 million molecules",
    "M10": "Speed in small and in large cells",
    "M11": "Each idea alone",
    "M12": "Speed in a hot gas, 6000 K",
}
SAME = ("block", "contestant", "kelvin")


def made_so_far():
    """For a gas and the number of a run: the files and seeds that hold
    it, with the run as the file has it."""
    held = collections.defaultdict(dict)
    for path in sorted(glob.glob(os.path.join(RESULTS, "molecules-*.json"))):
        with open(path) as f:
            for run in json.load(f).get("runs", []):
                if run.get("stopped"):  # with an error: there is no result
                    continue
                held[(run.get("gas"), run["id"])][(os.path.basename(path), run.get("seed", 1))] = run
    return held


def status():
    waits = []
    listed = []
    for gas in molecule_matrix.GASES:
        try:
            gases.GASES[gas]()
            listed.append(gas)
        except molecule_force.NotInYet:
            waits.append(gas)
            listed.append(STAND_IN)
    runs = molecule_matrix.matrix(gases_of_the_matrix=tuple(listed))
    with open(os.path.join(PAGE, "notes.json")) as f:
        notes = json.load(f)
    held = made_so_far()
    cells = collections.defaultdict(lambda: {"done": 0, "running": 0, "left": 0})
    for run in runs:
        gas = run["gas"]
        of_the_page = molecule_matrix.GASES[listed.index(gas)]
        cell = cells[(run["block"], of_the_page)]
        often = molecule_matrix.made_of(run)
        done = 0
        if gas != STAND_IN:
            done = sum(all(kept.get(key) == run.get(key) for key in SAME) for kept in held[(gas, run["id"])].values())
            done = min(done, often)
        running = often - done if run["id"] in notes.get("running", {}).get(of_the_page, []) else 0
        cell["done"] += done
        cell["running"] += running
        cell["left"] += often - done - running
    out = {
        "as_of": time.strftime("%d %B %Y, %H:%M").lstrip("0"),
        "spent": notes.get("spent", ""),
        "notes": notes.get("notes", []),
        "gases": [],
        "stages": [],
    }
    for gas in molecule_matrix.GASES:
        of_the_gas = [cell for (block, name), cell in cells.items() if name == gas]
        out["gases"].append({
            "key": gas, "name": NAMES[gas], "runs": sum(sum(cell.values()) for cell in of_the_gas),
            "note": "its constants are not in yet" if gas in waits else "",
        })
    for name, blocks in STAGES:
        stage = {"name": name, "blocks": []}
        for block in blocks:
            row = {"id": block, "asks": ASKS[block], "cells": {}}
            for gas in molecule_matrix.GASES:
                if (block, gas) in cells:
                    row["cells"][gas] = dict(cells[(block, gas)], note=notes.get("cells", {}).get("%s/%s" % (block, gas), ""))
            stage["blocks"].append(row)
        out["stages"].append(stage)
    for key in ("done", "running", "left"):
        out[key] = sum(cell[key] for cell in cells.values())
    out["runs"] = out["done"] + out["running"] + out["left"]
    return out


if __name__ == "__main__":
    state = status()
    with open(os.path.join(PAGE, "status.json"), "w") as f:
        json.dump(state, f, indent=1)
        f.write("\n")
    print("%d runs: %d done, %d running, %d not started (%s)" % (state["runs"], state["done"], state["running"], state["left"], state["as_of"]))
    for stage in state["stages"]:
        for row in stage["blocks"]:
            print("  %-4s %s" % (row["id"], "   ".join("%s %d/%d/%d" % (gas, c["done"], c["running"], c["left"]) for gas, c in row["cells"].items())))
