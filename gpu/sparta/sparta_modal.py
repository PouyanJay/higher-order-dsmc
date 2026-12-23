"""SPARTA on the graphics processors of Modal, for sparta_runs.py.

    modal run gpu/sparta/sparta_modal.py --what trial
    modal run gpu/sparta/sparta_modal.py --what speed
    modal run gpu/sparta/sparta_modal.py --what cylinder
    modal run gpu/sparta/sparta_modal.py --what cells
    modal run gpu/sparta/sparta_modal.py --what beside

The code is built for the card from its source, at one commit, as its
manual says (Section 5.3, the preset kokkos_cuda), and is run with the
options that the manual gives for one card. What a step costs depends on a
few of them: how the particles of a cell are listed, and how often the
particles are put back in the order of their cells. Each is tried, and
every try is kept. What comes back is written under results/gpu.

Cards of one kind are not all as fast: on some a lone thread takes a third
longer. So `beside` times SPARTA and our own code (ours.py) in turn on one
card, and does it on three.
"""

import json
import os
import sys
import time

import modal

HERE = os.path.dirname(os.path.abspath(__file__))
REMOTE = "/root/gpu"
COMMIT = "d45cd118e48c77190e32be8163a63e692d91a3e0"
PRICE = {"H100": 0.001192}  # dollars for a second, as in flow_modal.py

app = modal.App("hdsmc-sparta")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .entrypoint([])
    .apt_install("git", "cmake", "build-essential", "openmpi-bin", "libopenmpi-dev")
    .run_commands(
        "git init -q /opt/sparta && cd /opt/sparta && git fetch -q --depth 1 https://github.com/sparta/sparta.git %s && git checkout -q FETCH_HEAD" % COMMIT,
        "mkdir /opt/build && cd /opt/build && cmake -C /opt/sparta/cmake/presets/kokkos_cuda.cmake -DCMAKE_BUILD_TYPE=Release"
        " /opt/sparta/cmake && make -j 16 && find /opt/build -name 'spa_*' -type f",
    )
    .pip_install("cupy-cuda12x==13.6.0", "numpy==2.2.6")
    .add_local_dir(os.path.dirname(HERE), REMOTE, ignore=["__pycache__", "*.pyc"])
)


@app.function(gpu="H100!", image=image, cpu=4, memory=65536, timeout=7200)
def on_h100(job):
    import subprocess

    sys.path.insert(0, REMOTE + "/sparta")
    import sparta_runs

    began = time.time()
    card = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"], capture_output=True, text=True,
    ).stdout.strip()
    found = subprocess.run(["find", "/opt/build", "-name", "spa_*", "-type", "f"], capture_output=True, text=True).stdout.split()
    print("card:", card, found, flush=True)
    out = {"label": job["label"], "card": card, "commit": COMMIT, "runs": [], "stopped": []}
    for run in job["runs"]:
        if run["flow"] == "ours":
            # Our own code, in a process that leaves the card when it ends.
            done = subprocess.run(
                [sys.executable, REMOTE + "/sparta/ours.py"] + [str(word) for word in run["words"]], capture_output=True, text=True,
            )
            results = [json.loads(line[7:]) for line in done.stdout.splitlines() if line.startswith("RESULT ")]
            if done.returncode:
                print("stopped:", run, done.stderr[-1500:], flush=True)
                out["stopped"].append({"run": run, "error": done.stderr[-1500:]})
            if run["words"] == ["checks"]:
                out["checks"] = results[0] if results else None
                print("checks:", out["checks"], flush=True)
                if not results or results[0]["failed"]:
                    break
                continue
            out.setdefault("ours", []).extend(results)
            for r in results:
                print("ours, %d in cells of %d, %s: %.2f ms a step" % (r["particles"], r["per_cell"], r["contestant"], 1000.0 * r["seconds_per_step"]), flush=True)
            continue
        kind = {"cylinder": sparta_runs.cylinder, "sheared": sparta_runs.sheared}[run["flow"]]
        asked = {k: v for k, v in run.items() if k not in ("flow", "plist", "blocking")}
        options = ["-k", "on", "g", "1", "-sf", "kk", "-pk", "kokkos", "gpu/aware", "no", "plist", run.get("plist", "dense")]
        try:
            result = sparta_runs.made(
                kind(**asked), [found[0]], options, say=lambda line: print(line, flush=True),
                environment={"CUDA_LAUNCH_BLOCKING": "1"} if run.get("blocking") else None,
            )
        except Exception as error:
            print("stopped:", run, str(error)[-1500:], flush=True)
            out["stopped"].append({"run": run, "error": str(error)[-1500:]})
            continue
        result["asked"] = run
        out["runs"].append(result)
        print("%s: %.2f ms a step, %d particles, %.0f s in all%s" % (
            run, 1000.0 * result["seconds_per_step"], result["particles"], result["seconds_in_all"],
            ", drag %.4f (%.4f), heat %.4f (%.4f)" % (
                result["drag_over_the_published"], result["error_of_the_drag"], result["heat_over_the_published"],
                result["error_of_the_heat"]) if "wall" in result else ""), flush=True)
    out["seconds"] = time.time() - began
    return out


def jobs_of(what):
    if what == "trial":
        return {"trial": [
            dict(flow="sheared", particles=10000000, per_cell=500, optmove="yes"),
            dict(flow="sheared", particles=10000000, per_cell=500, optmove="no"),
            dict(flow="cylinder", label=0.01, particles=20000000, settle=5.0, time=5.0, coarse=200, levels=5, plist="sliced"),
        ]}
    if what == "speed":
        runs = []
        for particles in (10000000, 100000000):
            for per_cell in (50, 500, 5000, 50000):
                for plist in ("dense", "sliced"):
                    for reorder in (1, 10, 100):
                        runs.append(dict(flow="sheared", particles=particles, per_cell=per_cell, plist=plist, reorder=reorder))
        return {"speed": runs}
    if what == "beside":
        # In `speed`, putting the particles in order after every step was
        # never the fastest, and the list "sliced" at its best was never
        # faster than "dense" at its best. So "dense" is taken, and "flat",
        # which `speed` left out.
        runs = [dict(flow="ours", words=["checks"])]
        for particles in (10000000, 100000000):
            for per_cell in (50, 500, 5000, 50000):
                runs.append(dict(flow="ours", words=[particles, per_cell]))
                for plist in ("dense", "flat"):
                    for reorder in (10, 100):
                        runs.append(dict(flow="sheared", particles=particles, per_cell=per_cell, plist=plist, reorder=reorder))
        return {"beside-%d" % k: runs for k in (1, 2, 3)}
    if what == "options":
        # The cylinder, short, with what a step of it may be run with.
        short = dict(flow="cylinder", label=0.05, particles=20000000, settle=2.0, time=1.0, coarse=200, levels=3)
        return {"options": [dict(short, **more) for more in (
            dict(plist="sliced", partners="subcell", reorder=10), dict(plist="dense", partners="subcell", reorder=10),
            dict(plist="sliced", partners="random", reorder=10), dict(plist="sliced", partners="random", reorder=1),
            dict(plist="sliced", partners="random", reorder=100), dict(plist="dense", partners="random", reorder=10),
            dict(plist="sliced", partners="random", reorder=10, blocking=True),
        )]}
    if what == "cylinder":
        # The dense flow, which asks for more particles than a laptop can
        # follow; the other two are run there, by sparta_runs.py.
        dense = dict(flow="cylinder", label=0.01, settle=100.0, time=80.0, coarse=600, levels=6, plist="sliced", reorder=100)
        return {"cylinder-4e7": [dict(dense, particles=40000000)], "cylinder-2e7": [dict(dense, particles=20000000, seed=2)]}
    if what == "cells":
        # What the width of the cells does: under half a mean free path at
        # the wall too, for which they are divided once more.
        half = dict(flow="cylinder", fine=2.0, levels=7, plist="sliced", reorder=100, seed=2)
        return {
            "cells-0.05": [dict(half, label=0.05, particles=10000000, settle=60.0, time=100.0, coarse=1000)],
            "cells-0.01": [dict(half, label=0.01, particles=20000000, settle=100.0, time=80.0, coarse=600)],
        }
    raise SystemExit("what is %s?" % what)


@app.local_entrypoint()
def main(what: str = "trial", tag: str = ""):
    jobs = jobs_of(what)
    calls = {key: on_h100.spawn({"label": key, "runs": runs}) for key, runs in jobs.items()}
    folder = os.path.join(os.path.dirname(os.path.dirname(HERE)), "results", "gpu")
    seconds = 0.0
    for key, call in calls.items():
        out = call.get()
        seconds += out["seconds"]
        path = os.path.join(folder, "sparta-H100-%s%s.json" % (key, "-" + tag if tag else ""))
        with open(path, "w") as f:
            json.dump(out, f, indent=1)
        print("%s: %d runs, %d stopped, %.0f s on %s -> %s" % (key, len(out["runs"]), len(out["stopped"]), out["seconds"], out["card"], path))
    print("about %.2f dollars" % (seconds * PRICE["H100"]))
