"""The experiment on a flow, on the graphics processors of Modal.

    modal run gpu/flow_modal.py --what checks --card L4
    modal run gpu/flow_modal.py --what runs --card H100 --blocks F1,F2,F3,F4,F5,F6,V
    modal run gpu/flow_modal.py --what runs --card B200 --blocks F7
    modal run gpu/flow_modal.py --what runs --card H100 --matrix second --blocks G,H,B,D,M,T,S
    modal run gpu/flow_modal.py --what runs --card B200 --matrix second --blocks R --kinds timing
    modal run gpu/flow_modal.py --what runs --card H100 --matrix path --blocks P1,P2,P3,P4,P5
    modal run gpu/flow_modal.py --what runs --card H100 --matrix shock --blocks W1,W2,W3,W4
    modal run gpu/flow_modal.py --what runs --card H100 --matrix shock --blocks W5 --tag stages
    modal run gpu/flow_modal.py --what runs --card H100 --matrix stream --blocks C1,C2,C3,C4,C5,C6 --split 2e+07:4
    modal run gpu/flow_modal.py --what runs --card H100 --matrix second --blocks V --tag vortex
    modal run gpu/flow_modal.py --what runs --card H100 --matrix second --blocks V --from-seed 2 --tag vortex-2
    modal run gpu/flow_modal.py --what checks --card H100 --matrix molecules --long-checks
    modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --blocks M1,M2 --tag molecules

Every call first makes the checks of checks.py, flow_checks.py,
gas_checks.py and cylinder_checks.py on the card it was given, and makes
no run if one of them fails; a call of the matrix of the followed paths
makes those of flow_checks.py and path_checks.py, which are the ones of
its gas, a call of the matrix of the shock wave those of
shock_checks.py beside them, and one of the stream past a cylinder those
of stream_checks.py. A call of the matrix of molecules that turn makes
those of molecule_checks.py, and those of path_checks.py beside them, for
the atoms that the same kernels follow. The runs of
a call are shared out among a few cards of the one kind, the gases of one
size together. Each run is written to a Modal volume as it is made, and a
call that is made again takes up where the one before it stopped. What
comes back is written under results/gpu.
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
    "L4": ("L4", 0.000206),
    "A100": ("A100-80GB", 0.000747),
    "H100": ("H100!", 0.001192),
    "B200": ("B200", 0.002081),
}

app = modal.App("hdsmc-gpu-flow")
# The C compiler is for the plans of the cells, which are checked on the
# kernels of the laptop wherever the checks are run.
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .entrypoint([])
    .apt_install("gcc")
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
    import cylinder_checks
    import flow
    import flow_checks
    import flow_experiment
    import gas_checks
    import molecule_checks
    import path_checks
    import second_matrix
    import shock_checks
    import stream_checks
    from backends import Gpu
    from flow_backends import FlowGpu

    # Whether the cells begin settled (flow.py): the checks too.
    flow.SETTLED_START = bool(job.get("settled"))

    def make(particles):
        cupy.get_default_memory_pool().free_all_blocks()
        return FlowGpu(particles)

    def make_still(particles):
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

    # Every flow of the job is laid out before the checks: a run that this
    # card does not know how to lay out then costs seconds, and not the
    # checks (20 December 2026, two jobs).
    if job.get("matrix") == "molecules":
        for run in job["runs"]:
            if run["what"] in ("wave", "timing"):
                flow_experiment.gap_of(run)
            elif run["what"] == "shock":
                import shock_matrix

                shock_matrix.gap_of(run)

    def say(line):
        print(line, flush=True)

    long = job.get("long_checks", False)
    if job.get("matrix") == "shock":
        reports = [
            flow_checks.all_flow_checks(make, job["particles_of_the_checks"], say=say),
            path_checks.all_path_checks(
                make, job["particles_of_the_checks"], say=say, particles_of_the_wave=job["particles_of_the_wave"]
            ),
            shock_checks.all_shock_checks(make, job["particles_of_the_checks"], say=say),
        ]
    elif job.get("matrix") == "stream":
        reports = [
            flow_checks.all_flow_checks(make, job["particles_of_the_checks"], say=say),
            path_checks.all_path_checks(
                make, job["particles_of_the_checks"], say=say, particles_of_the_wave=job["particles_of_the_wave"]
            ),
            stream_checks.all_stream_checks(make, job["particles_of_the_checks"], say=say),
        ]
    elif job.get("matrix") == "molecules":
        reports = [
            path_checks.all_path_checks(
                make, job["particles_of_the_checks"], say=say, particles_of_the_wave=job["particles_of_the_wave"]
            ),
            molecule_checks.all_molecule_checks(
                make, min(job["particles_of_the_checks"], 400000), say=say, long=long, particles_of_the_long=200000
            ),
        ]
    elif job.get("matrix") == "path":
        reports = [
            flow_checks.all_flow_checks(make, job["particles_of_the_checks"], say=say),
            path_checks.all_path_checks(
                make, job["particles_of_the_checks"], say=say, long=long,
                particles_of_the_wave=job["particles_of_the_wave"],
            ),
        ]
    else:
        reports = [
            checks.all_checks(make_still, job["particles_of_the_checks"], say=say, seeds=2),
            flow_checks.all_flow_checks(
                make, job["particles_of_the_checks"], say=say, particles_of_the_wave=job["particles_of_the_wave"]
            ),
            gas_checks.all_gas_checks(make, job["particles_of_the_checks"], say=say, long=long),
            cylinder_checks.all_cylinder_checks(make, job["particles_of_the_checks"], say=say, long=long),
        ]
    out["checks"] = [line for report in reports for line in report.lines]
    out["checks_made"] = sum(1 for line in out["checks"] if not line.startswith("note"))
    out["checks_failed"] = sum(report.failed for report in reports)
    out["seconds_of_the_checks"] = time.time() - began
    if out["checks_failed"]:
        say("%d checks failed: no run is made" % out["checks_failed"])
        out["seconds"] = time.time() - began
        return out

    os.makedirs(KEPT, exist_ok=True)
    path = os.path.join(KEPT, job["label"] + ".jsonl")
    made = {}
    # A run kept from an earlier call is taken for done only if it was
    # asked for in the same way: the numbers of the runs mean another run
    # once the matrix has changed. What a run may be asked for anew, or
    # writes over, is left out of the question.
    asked = {run["id"]: json.loads(json.dumps(run)) for run in job["runs"]}
    other = ("seeds", "from_seed", "ways")

    def the_same(result):
        run = asked.get(result["id"])
        return run is not None and all(result.get(k) == v for k, v in run.items() if k not in other)

    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                result = json.loads(line)
                # A run that stopped with an error is made again.
                if the_same(result) and not result.get("stopped"):
                    made[(result["id"], result["seed"])] = result

    def done(result):
        result["card"] = card
        made[(result["id"], result["seed"])] = result
        with open(path, "a") as f:
            f.write(json.dumps(result) + "\n")
        volume.commit()

    # A job that would outlast its card stops in good time, and the call
    # made again takes up from there.
    for run in sorted(job["runs"], key=lambda r: (r["particles"], r["id"])):
        if time.time() - began > job["seconds_at_the_most"]:
            say("out of time: the call made again takes up from here")
            out["out_of_time"] = True
            break
        try:
            matrix = second_matrix if job.get("matrix") in ("second", "path", "shock", "stream", "molecules") else flow_experiment
            matrix.some_runs(make_kept(make), [run], say=say, done=done, made=made)
        except Exception as error:  # a run that the card has no room for
            say("the run %s stopped: %r" % (run["id"], error))
            out.setdefault("stopped", []).append({"id": run["id"], "error": repr(error)[:400]})
            make_kept.backend = None
            cupy.get_default_memory_pool().free_all_blocks()
    out["runs"] = [made[key] for key in sorted(made)]
    out["seconds"] = time.time() - began
    return out


def make_kept(make):
    """Gives the backend of the run before again if it is of the same
    size, so that a gas of a billion particles is laid out once."""
    def of(particles):
        if make_kept.backend is None or make_kept.backend.particles != particles:
            make_kept.backend = None
            make_kept.backend = make(particles)
        return make_kept.backend

    return of


make_kept.backend = None


# A card cuts its job after 90 minutes, and a run that is cut is lost. So
# a job starts no run in its last half hour: a run that has started then
# has half an hour to end, which the longest run of a million molecules of
# nitrogen (Bird's scheme in batches, 24 minutes) needs. The cut was at 55
# minutes and the last start at 45 until 20 December 2026.
#
# A call may be given a later cut by HDSMC_JOB_MINUTES in its environment,
# which is read where the call is made:
#
#     HDSMC_JOB_MINUTES=150 modal run gpu/flow_modal.py ...
#
# That was done for M3 and M4 of carbon dioxide (the author's word of 20
# December 2026), whose three runs at a temperature need more than 90
# minutes of one card with the checks before them. The runs of a job are
# made in the order of their numbers, Bird's scheme first, so the runs
# that start late are those of H-DSMC, which are the short ones.
CUT_AFTER = 60 * int(os.environ.get("HDSMC_JOB_MINUTES", "90"))
NO_RUN_AFTER = CUT_AFTER - 1800.0


def _on(card):
    return dict(gpu=CARDS[card][0], image=image, cpu=2, memory=16384, timeout=CUT_AFTER, volumes={KEPT: volume})


@app.function(**_on("L4"))
def on_l4(job):
    return work(job)


@app.function(**_on("A100"))
def on_a100(job):
    return work(job)


@app.function(**_on("H100"))
def on_h100(job):
    return work(job)


@app.function(**_on("B200"))
def on_b200(job):
    return work(job)


FUNCTIONS = {"L4": on_l4, "A100": on_a100, "H100": on_h100, "B200": on_b200}


def shared_out(runs, jobs_of_a_block):
    """The runs of a call in jobs: the gases of one block and one size
    together, and a block of many long runs in a few jobs of its own."""
    jobs = {}
    for run in runs:
        key = "%s-%.0e" % (run["block"], run["particles"])
        jobs.setdefault(key, []).append(run)
    out = {}
    for key, of_the_job in jobs.items():
        parts = jobs_of_a_block.get(key.split("-")[0], 1)
        if parts == 1:
            out[key] = of_the_job
        else:
            for part in range(parts):
                out["%s-%d" % (key, part)] = of_the_job[part::parts]
    return out


@app.local_entrypoint()
def main(
    what: str = "checks",
    card: str = "L4",
    blocks: str = "F1,F2,F3,F4,F5,F6,V",
    most_particles: int = 0,
    fewer: int = 1,
    particles_of_the_checks: int = 4000000,
    particles_of_the_wave: int = 20000000,
    split: str = "F5:4,F4:3",
    tag: str = "flow",
    matrix: str = "first",
    kinds: str = "",
    long_checks: bool = False,
    shorter: float = 1.0,
    seeds: int = 0,
    from_seed: int = 1,
    contestants: str = "",
    wave: int = 20000000,
    gases_of_the_runs: str = "",
    ids: str = "",
    trial: float = 0.0,
    settled: bool = False,
):
    """`fewer` makes every gas that many times smaller, by its copies or,
    where it has one copy, by its cells: for a trial on a small card.
    `settled` has every cell begin with its plan settled (flow.py), which
    no run of the paper did."""
    sys.path.insert(0, HERE)
    import flow
    import flow_experiment
    import molecule_matrix
    import path_matrix
    import second_matrix
    import shock_matrix
    import stream_matrix

    function = FUNCTIONS[card]
    name = (tag + "-" if tag else "") + card
    common = {
        "particles_of_the_checks": particles_of_the_checks,
        "particles_of_the_wave": particles_of_the_wave,
        "seconds_at_the_most": NO_RUN_AFTER,
        "matrix": matrix,
        "long_checks": long_checks,
        "settled": settled,
    }
    if what == "checks":
        jobs = {"checks": dict(common, label=name + "-checks", runs=[])}
    else:
        wanted = blocks.split(",")
        if matrix in ("second", "path", "shock", "stream", "molecules"):
            # `kinds` keeps the runs of some kinds: "timing", or what a
            # run to its end is measured by. `wave` is the particles of
            # the shear wave of the followed paths, and of that of the
            # molecules where it is set to another number than its own.
            every = {
                "second": lambda: second_matrix.matrix(fewer), "path": lambda: path_matrix.matrix(fewer, wave),
                "shock": lambda: shock_matrix.matrix(fewer), "stream": lambda: stream_matrix.matrix(fewer),
                "molecules": lambda: molecule_matrix.matrix(
                    fewer, gases_of_the_matrix=tuple(gases_of_the_runs.split(",")) if gases_of_the_runs else molecule_matrix.GASES,
                    **({} if wave == 20000000 else {"particles_of_the_wave": wave}),
                ),
            }[matrix]()
            runs = [run for run in every if run["block"] in wanted]
            if matrix == "molecules" and not every:
                print("the constants of the gases are not typed in yet (molecule_force.py): the matrix has no runs")
            if gases_of_the_runs:
                runs = [run for run in runs if run.get("gas") in gases_of_the_runs.split(",")]
            if kinds:
                runs = [run for run in runs if run["what"] in kinds.split(",")]
            if contestants:
                runs = [run for run in runs if run["contestant"] in contestants.split(",")]
            # The runs of a block that a call before did not get to.
            if ids:
                runs = [run for run in runs if run["id"] in ids.split(",")]
            # For a trial: `shorter` divides the time of every run that is
            # taken to its end, and `seeds` is the most seeds of a run.
            for run in runs:
                for key in ("time", "settle"):
                    if key in run and shorter != 1.0:
                        run[key] /= shorter
                if seeds and "seeds" in run:
                    run["seeds"] = min(seeds, run["seeds"])
                # Fewer seconds for the trial of the ways, for a timing
                # made again whose slow ways are known.
                if trial and "trial" in run:
                    run["trial"] = trial
                # A gas made again: other seeds than those made before.
                if from_seed > 1:
                    run["from_seed"] = from_seed
                    run["seeds"] = max(1, seeds)
        else:
            runs = [run for run in flow_experiment.matrix() if run["block"] in wanted]
        if fewer > 1 and matrix == "first":
            for run in runs:
                if run["copies"] >= fewer:
                    run["copies"] //= fewer
                else:
                    run["per_cell"] //= fewer
                gap = flow.FLOWS[run["flow"]](run["copies"], run["per_cell"], run["zeta"])
                run["particles"], run["cells"] = gap.particles, gap.cells
        if most_particles:
            runs = [run for run in runs if run["particles"] <= most_particles]
        # A run whose cells begin settled says so in what it leaves, and is
        # not taken for one kept from a call without it.
        if settled:
            for run in runs:
                run["settled"] = True
        parts = {pair.split(":")[0]: int(pair.split(":")[1]) for pair in split.split(",") if pair}
        if matrix in ("second", "path", "shock", "stream", "molecules"):
            # Every job makes the checks first, so the runs of the second
            # matrix are shared out by their size alone, in as many jobs
            # as `split` gives the size ("1e+09:4"), the long runs dealt
            # out among them.
            sizes = {}
            for run in sorted(runs, key=lambda r: (r["what"] == "timing", r["id"])):
                sizes.setdefault("%.0e" % run["particles"], []).append(run)
            shared = {}
            for size, of_the_size in sizes.items():
                count = parts.get(size, 1)
                for part in range(count):
                    shared[size if count == 1 else "%s-%d" % (size, part)] = of_the_size[part::count]
        else:
            shared = shared_out(runs, parts)
        jobs = {key: dict(common, label="%s-%s" % (name, key), runs=of_the_job) for key, of_the_job in shared.items()}
    print("%d jobs on %s: %s" % (len(jobs), card, ", ".join("%s (%d runs)" % (k, sum(r.get("seeds", 1) for r in j["runs"])) for k, j in jobs.items())))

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
            "%s: %d checks (%d failed), %d runs, %.0f s on %s%s -> %s"
            % (
                key, len(out["checks"]), out["checks_failed"], len(out["runs"]), out["seconds"], out["card"],
                ", out of time" if out.get("out_of_time") else "", path,
            )
        )
        for stopped in out.get("stopped", []):
            print("  stopped: %s %s" % (stopped["id"], stopped["error"]))
    print("about %.2f dollars of %s (%.0f s of card)" % (seconds * CARDS[card][1], card, seconds))
