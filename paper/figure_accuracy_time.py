"""Accuracy against computing time: figures/accuracy-time.pdf.

    uv run python figure_accuracy_time.py

(a) A billion particles in one cell with a cheap collision, taken to two
mean collision times (block D); (b) four hundred thousand particles whose
collision costs ten thousand turns (block C), where the error is that of
the theory; (c) a shear wave in fifty million argon atoms whose collisions
are followed along their paths, taken to its end (blocks P5 and P7).
"""

import math

import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import stored
import style
from style import BOLD, INK, QUIET, THIRD, TWO, badge, fall, glow, headline, mixed, plt, said, save
from analysis import error_at_the_time  # noqa: E402  (from ../gpu, by stored)

ORDER = ("nanbu", "hdsmc-2", "hdsmc-3", "hdsmc-4")


def a_billion():
    """(method, seconds, error, its scatter, the error by the theory)."""
    kinds = {}
    for run in stored.card("final-H100-D.json"):
        kinds.setdefault((run["contestant"], run["steps"]), []).append(run)
    out = []
    for (name, _), runs in sorted(kinds.items()):
        last = [r["measured"][-1] for r in runs]
        true = last[0]["boltzmann_leaves"][0]
        mean, error = stored.mean_and_error([m["stress_left"] / true - 1.0 for m in last])
        seconds = sum(r["seconds_to_the_time"] for r in runs) / len(runs)
        out.append((name, seconds, abs(mean), error, abs(last[0]["scheme_leaves"][0] / true - 1.0)))
    return out


def costly():
    out = []
    for run in stored.card("final-H100-C.json"):
        if run["cost"] == 10000 and run["particles"] == 400000 and run["contestant"] != "bird-cells":
            out.append((run["contestant"], run["seconds_per_step"] * 2.0 / run["zeta"], abs(error_at_the_time(run["contestant"], run["zeta"]))))
    return out


def argon():
    kinds = {}
    for run in stored.card("path-wave-H100-5e+07-?.json") + stored.card("path-parts-H100-5e+07-?.json") + stored.card("path-lean-H100-5e+07.json"):
        if run["what"] == "wave" and run["gas"] == "followed":
            kinds.setdefault((run["contestant"], run["zeta"]), []).append(run)
    out = []
    for (name, step), runs in sorted(kinds.items()):
        seconds = min(r["seconds_to_the_end"] for r in runs)
        out.append((name, step, seconds, sum(r["viscosity"] for r in runs) / len(runs) - 1.0, runs[0]["by_its_step"] - 1.0, len(runs)))
    return out


def plain(axis, which, ticks):
    side = getattr(axis, which + "axis")
    side.set_major_locator(FixedLocator(ticks))
    side.set_minor_locator(NullLocator())
    if side.axis_name == "x":
        side.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))


def arrow(axis, start, end, colour=QUIET, bend=0.0):
    axis.annotate("", end, xytext=start, arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.16", color=colour, linewidth=1.0,
                  shrinkA=0, shrinkB=0, connectionstyle="arc3,rad=%g" % bend), zorder=7)


def main():
    figure, (one, two, three) = plt.subplots(1, 3, figsize=(TWO, 0.43 * TWO))
    figure.subplots_adjust(left=0.065, right=0.985, bottom=0.14, top=0.83, wspace=0.27)

    # A billion particles: the same time, whatever the error.
    found = a_billion()
    noise = 2.0 * sum(r[3] for r in found) / len(found)
    one.set_yscale("log")
    one.set_xlim(0.0, 0.93)
    one.set_ylim(1e-5, 1.0)
    picture = np.linspace(0.75, 0.0, 200)[:, None, None] * np.array([0.0, 0.0, 0.0, 1.0]) + np.array([0.925, 0.933, 0.95, 0.0])
    top = math.log10(noise / 1e-5) / 5.0
    one.imshow(picture, extent=(0.0, 1.0, 0.0, top), transform=one.transAxes, origin="lower", aspect="auto", zorder=0.6, interpolation="bilinear")
    one.set_xlim(0.0, 0.93)
    one.set_ylim(1e-5, 1.0)
    one.text(0.02, 1.25e-5, "the noise of the runs", fontsize=6.4, color=QUIET, va="bottom")
    for name in ORDER[:3]:
        m = style.method(name)
        some = sorted((r for r in found if r[0] == name), key=lambda r: r[1])
        some = [r for k, r in enumerate(some) if k == 0 or r[4] > 0.4 * noise]
        xs, ys = [r[1] for r in some], [max(r[2], 1.5e-5) for r in some]
        glow(one, xs, ys, m.colour, 1.5)
        one.plot(xs, ys, linestyle="none", zorder=5, **m.points(4.6))
        badge(one, xs[0], ys[0], m, across=(-10 if name != "nanbu" else 0, 0 if name != "nanbu" else 9), size=6.8)
    bird = next(r for r in found if r[0] == "bird-batches")
    one.plot([bird[1]], [bird[2]], linestyle="none", zorder=6, **style.method("bird-batches").points(5.4))
    badge(one, bird[1], bird[2], style.method("bird-batches"), across=(0, 11), size=6.8)
    third = min((r for r in found if r[0] == "hdsmc-3"), key=lambda r: r[1])
    arrow(one, (bird[1] - 0.03, bird[2] * 1.0), (0.33, bird[2]), THIRD)
    said(one, "%.1f× faster" % (bird[1] / third[1]), (0.565, bird[2] * 1.75), mixed(THIRD, INK, 0.25), 7.2, True)
    plain(one, "x", [0, 0.2, 0.4, 0.6, 0.8])
    plain(one, "y", [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0])
    one.set_xlabel("Seconds of the card")
    one.set_ylabel("Error of the stress")
    headline(one, "a", "A billion particles", "One cell, a cheap collision")

    # A costly collision: Nanbu's way to the same error is a longer one.
    rows = costly()
    two.set_xscale("log")
    two.set_yscale("log")
    two.set_xlim(2.3, 420.0)
    two.set_ylim(1e-4, 1.0)
    nanbu = sorted((1e3 * t, e) for n, t, e in rows if n.startswith("nanbu"))
    m = style.method("nanbu")
    glow(two, [p[0] for p in nanbu], [p[1] for p in nanbu], m.colour, 1.5)
    two.plot([p[0] for p in nanbu], [p[1] for p in nanbu], linestyle="none", zorder=5, **m.points(4.8))
    badge(two, nanbu[0][0], nanbu[0][1], m, across=(0, 10), size=6.8)
    for (x, y), text in zip(nanbu[1:], ("a step in 16 parts", "in 160")):
        two.annotate(text, (x, y), xytext=(6, 4), textcoords="offset points", fontsize=6.6, color=QUIET)
    bird = next(1e3 * t for n, t, _ in rows if n.startswith("bird"))
    two.axvline(bird, color=INK, linewidth=1.5, zorder=3)
    badge(two, bird, 0.35, style.method("bird-batches"), size=6.8)
    two.annotate("no error\nof the step", (bird, 0.35), xytext=(9, 0), textcoords="offset points", fontsize=6.6, color=QUIET, va="center", linespacing=1.15)
    for name in ("hdsmc-2", "hdsmc-3"):
        t, e = next((1e3 * t, e) for n, t, e in rows if n == name)
        two.plot([t], [e], linestyle="none", zorder=6, **style.method(name).points(5.2))
        badge(two, t, e, style.method(name), across=(0, 10), size=6.8)
        if name == "hdsmc-3":
            two.plot([t, nanbu[-1][0]], [e, e], color=THIRD, linewidth=0.9, dashes=(1, 2.6), dash_capstyle="round", zorder=2)
            said(two, "%.0f× faster than Nanbu\nfor the same error" % (nanbu[-1][0] / t), (18.5, e * 0.38), mixed(THIRD, INK, 0.25), 7.2, True, linespacing=1.25, ha="left")
    plain(two, "x", [3, 10, 30, 100, 300])
    plain(two, "y", [1e-4, 1e-3, 1e-2, 1e-1, 1.0])
    two.set_xlabel("Milliseconds of the card")
    headline(two, "b", "A costly collision", "10 000 turns each, 400 000 particles")

    # Argon, its whole wave.
    three.set_xlim(45.0, 250.0)
    three.set_ylim(-1.35, 1.65)
    three.axhspan(-0.5, 0.5, color=style.SECOND, alpha=0.055, linewidth=0, zorder=0.4)
    three.axhline(0.0, color=INK, linewidth=0.9, zorder=1)
    best = {}
    for name, step, seconds, value, by, runs in argon():
        m = style.method(name)
        three.plot([seconds], [100.0 * value], linestyle="none", zorder=4, **m.points(5.0))
        if abs(value) < 0.0035 and (m.badge not in best or seconds < best[m.badge][0]):
            best[m.badge] = (seconds, 100.0 * value, m)
    for key, (x, y, m) in best.items():
        if key in "B123":
            badge(three, x, y, m, across=(0, 12 if key in "2B1" else -11), size=6.8)
    said(three, "Nanbu's step\nthins the gas", (96.0, -0.98), QUIET, 6.8, ha="left", linespacing=1.2)
    three.text(247.0, -0.43, "within half a percent", fontsize=6.6, color=QUIET, ha="right", va="bottom")
    plain(three, "x", [50, 100, 150, 200, 250])
    plain(three, "y", [-1, -0.5, 0, 0.5, 1, 1.5])
    three.set_xlabel("Seconds of the card")
    three.set_ylabel("Error of the viscosity (%)", labelpad=3)
    headline(three, "c", "Real argon, a whole flow", "A wave of 50 million atoms, to its end")
    save(figure, "accuracy-time")


if __name__ == "__main__":
    main()
