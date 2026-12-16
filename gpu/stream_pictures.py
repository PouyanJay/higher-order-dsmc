"""Takes the pictures out of the results of the stream past a cylinder.

    python3 gpu/stream_pictures.py

A run with a picture has five numbers for each of its cells, and the
files under results/gpu would be hundreds of megabytes. This joins the
pictures of the seeds of a run into their mean, puts those that the paper
draws into results/gpu/stream-pictures.npz, and writes the files again
without any. A picture is named by the label of the density, the step and
the scheme: "0.05 0.01 hdsmc-3". Its rows are the cells, column after
column from the rear to the front and each from the wall outwards; what
the five numbers are, every run says under `field_of`.

Run it once, after the runs. The files without pictures are left alone.
"""

import glob
import json
import os

import numpy as np

RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "gpu")
OUT = os.path.join(RESULTS, "stream-pictures.npz")
# The label, the step and the schemes of those that are kept.
KEPT = {
    (0.25, 0.01): ("hdsmc-3",),
    (0.05, 0.01): ("bird-batches", "nanbu", "hdsmc-3"),
    (0.05, 0.04): ("bird-batches", "nanbu", "hdsmc-3"),
    (0.01, 0.01): ("hdsmc-3",),
}


def scheme_of(contestant):
    """The scheme without the parts of its step."""
    words = contestant.split("-")
    return contestant if words[0] == "bird" else "nanbu" if words[0] == "nanbu" else "-".join(words[:2])


def main():
    sums, files = {}, []
    for path in sorted(glob.glob(os.path.join(RESULTS, "stream-H100-*.json"))):
        with open(path) as f:
            out = json.load(f)
        some = False
        for run in out["runs"]:
            rows = run.pop("field", None)
            if rows is None:
                continue
            some = True
            run["picture_in"] = os.path.basename(OUT)
            label, step, scheme = run["label"], round(run["time_step"], 6), scheme_of(run["contestant"])
            if scheme not in KEPT.get((label, step), ()):
                run["picture_in"] = None
                continue
            rows = np.array([[np.nan if v is None else v for v in row] for row in rows], float)
            sums.setdefault("%g %g %s" % (label, step, scheme), []).append(rows)
        if some:
            files.append((path, out))
    if not files:
        print("no pictures are left in the files")
        return
    means = {name: np.nanmean(some, axis=0).astype(np.float32) for name, some in sums.items()}
    np.savez_compressed(OUT, **means)
    for path, out in files:
        with open(path, "w") as f:
            json.dump(out, f, indent=1)
    for name, some in sorted(sums.items()):
        print("%-24s the mean of %d seeds, %d cells" % (name, len(some), len(some[0])))
    print("%s: %.1f megabytes" % (OUT, os.path.getsize(OUT) / 1e6))


if __name__ == "__main__":
    main()
