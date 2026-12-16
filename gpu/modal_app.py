"""The experiment on the graphics processors of Modal.

    modal run gpu/modal_app.py --what checks --card L4
    modal run gpu/modal_app.py --what runs --card H100 --blocks A,B,C,D
    modal run gpu/modal_app.py --what runs --card B200 --blocks E
    modal run gpu/modal_app.py --what runs --card H100 --blocks K,L --seeds-of-d 8 --tag beside

Every call first makes the checks of checks.py on the card it was given,
and makes no run if one of them fails. The runs of a call are shared out
among a few cards of the one kind, the gases of one size together, so that
the contestants of a gas are timed on the same card one after another.
Each run is written to a Modal volume as it is made, and a call that is
made again takes up where the one before it stopped. What comes back is
written under results/gpu.
"""

import json
import os
import sys
import time

import modal

HERE = os.path.dirname(os.path.abspath(__file__))
REMOTE = "/root/gpu"
KEPT = "/kept"

# Dollars for a second of each card, from modal.com/pricing in December
# 2026, to keep count of what a call costs. "H100!" asks for that card and
# no other: without the mark Modal may give an H200 in its place.
CARDS = {
    "T4": ("T4", 0.000150),
    "L4": ("L4", 0.000206),
    "A10": ("A10", 0.000275),
    "A100": ("A100-80GB", 0.000747),
    "H100": ("H100!", 0.001192),
    "H200": ("H200", 0.001386),
    "B200": ("B200", 0.002081),
}

app = modal.App("hdsmc-gpu-experiment")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .entrypoint([])
    .pip_install("cupy-cuda12x==13.6.0", "numpy==2.2.6")
    .add_local_dir(HERE, REMOTE, ignore=["__pycache__", "*.pyc"])
)
volume = modal.Volume.from_name("hdsmc-gpu-experiment", create_if_missing=True)


def work(job):
    """One call on one card: the checks, and then the runs of the job."""
    sys.path.insert(0, REMOTE)
    began = time.time()
    import subprocess

    import cupy

    import checks
    import experiment
    from backends import Gpu

    def make(particles):
        cupy.get_default_memory_pool().free_all_blocks()
        return Gpu(particles)

    card = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"],
        capture_output=True, text=True,
    ).stdout.strip()
    out = {
        "label": job["label"],
        "card": card,
        "cupy": cupy.__version__,
        "cuda": cupy.cuda.runtime.runtimeGetVersion(),
        "checks": [],
        "runs": [],
    }
    print("card:", card, flush=True)

    def say(line):
        print(line, flush=True)

    report = checks.all_checks(make, job["particles_of_the_checks"], say=say, seeds=job["seeds_of_the_checks"])
    out["checks"] = report.lines
    out["checks_failed"] = report.failed
    out["seconds_of_the_checks"] = time.time() - began
    if report.failed:
        say("%d checks failed: no run is made" % report.failed)
        out["seconds"] = time.time() - began
        return out

    os.makedirs(KEPT, exist_ok=True)
    path = os.path.join(KEPT, job["label"] + ".jsonl")
    made = {}
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                result = json.loads(line)
                made[(result["id"], result["seed"])] = result
    for seed in job["seeds"]:
        to_make = [run for run in job["runs"] if (run["id"], seed) not in made]

        def done(result):
            result["card"] = card
            made[(result["id"], result["seed"])] = result
            with open(path, "a") as f:
                f.write(json.dumps(result) + "\n")
            volume.commit()

        experiment.some_runs(make, to_make, say=say, seeds=(seed,), budget=job["budget"], done=done)
    out["runs"] = [made[key] for key in sorted(made)]
    out["seconds"] = time.time() - began
    return out


def _on(card):
    return dict(gpu=CARDS[card][0], image=image, cpu=2, memory=16384, timeout=3000, volumes={KEPT: volume})


@app.function(**_on("T4"))
def on_t4(job):
    return work(job)


@app.function(**_on("L4"))
def on_l4(job):
    return work(job)


@app.function(**_on("A10"))
def on_a10(job):
    return work(job)


@app.function(**_on("A100"))
def on_a100(job):
    return work(job)


@app.function(**_on("H100"))
def on_h100(job):
    return work(job)


@app.function(**_on("H200"))
def on_h200(job):
    return work(job)


@app.function(**_on("B200"))
def on_b200(job):
    return work(job)


FUNCTIONS = {
    "T4": on_t4, "L4": on_l4, "A10": on_a10, "A100": on_a100, "H100": on_h100, "H200": on_h200,
    "B200": on_b200,
}


def shared_out(runs):
    """The runs of a call in a few jobs, the gases of one size together."""
    jobs = {}
    for run in runs:
        if run["block"] == "A":
            key = "A-%.0e" % run["particles"] if run["particles"] >= 10**8 else "A-small"
        else:
            key = run["block"]
        jobs.setdefault(key, []).append(run)
    return jobs


@app.local_entrypoint()
def main(
    what: str = "checks",
    card: str = "L4",
    blocks: str = "A,B,C,D",
    most_particles: int = 0,
    particles_of_the_checks: int = 10000000,
    seeds_of_the_checks: int = 2,
    budget: float = 30.0,
    seeds_of_d: int = 16,
    tag: str = "",
):
    sys.path.insert(0, HERE)
    import experiment

    function = FUNCTIONS[card]
    name = (tag + "-" if tag else "") + card
    common = {
        "particles_of_the_checks": particles_of_the_checks,
        "seeds_of_the_checks": seeds_of_the_checks,
        "budget": budget,
    }
    if what == "checks":
        jobs = {"checks": dict(common, label=name + "-checks", runs=[], seeds=[])}
    else:
        wanted = blocks.split(",")
        runs = [run for run in experiment.matrix() if run["block"] in wanted]
        if most_particles:
            runs = [run for run in runs if run["particles"] <= most_particles]
        jobs = {
            key: dict(common, label="%s-%s" % (name, key), runs=of_the_job, seeds=list(range(1, seeds_of_d + 1)) if key in ("D", "K") else [1])
            for key, of_the_job in shared_out(runs).items()
        }
    print("%d jobs on %s: %s" % (len(jobs), card, ", ".join("%s (%d runs)" % (k, len(j["runs"])) for k, j in jobs.items())))

    calls = {key: function.spawn(job) for key, job in jobs.items()}
    folder = os.path.join(os.path.dirname(HERE), "results", "gpu")
    os.makedirs(folder, exist_ok=True)
    seconds = 0.0
    for key, call in calls.items():
        try:
            out = call.get()
        except Exception as error:  # the runs made so far are on the volume
            print("the job %s stopped: %r" % (key, error))
            continue
        seconds += out["seconds"]
        path = os.path.join(folder, out["label"] + ".json")
        with open(path, "w") as f:
            json.dump(out, f, indent=1)
        print(
            "%s: %d checks (%d failed), %d runs, %.0f s on %s -> %s"
            % (key, len(out["checks"]), out["checks_failed"], len(out["runs"]), out["seconds"], out["card"], path)
        )
    print("about %.2f dollars of %s (%.0f s of card)" % (seconds * CARDS[card][1], card, seconds))
