"""Accuracy against computing time: figures-2/accuracy-time.pdf.

    uv run python second/accuracy_time.py

(a) A billion particles in one cell with a cheap collision, taken to two
mean collision times (block D); (b) four hundred thousand particles whose
collision costs ten thousand turns (block C), where the error is that of
the theory; (c) a shear wave in fifty million argon atoms whose collisions
are followed along their paths, taken to its end (blocks P5 and P7).
"""

from look import FULL, INK, PERI, SIZE, SOFT, arrow, beside, method, names, plain, plt, power, put, save, title, words

from figure_accuracy_time import ORDER, a_billion, argon, costly


def main():
    figure = plt.figure(figsize=(FULL, 0.375 * FULL))
    one, two, three = (put(figure, 0.056 + 0.338 * k, 0.034, 0.255, 0.272) for k in range(3))

    # A billion particles: the same time, whatever the error.
    found = a_billion()
    noise = 2.0 * sum(r[3] for r in found) / len(found)
    one.set_yscale("log")
    one.set_xlim(0.0, 0.9)
    one.set_ylim(1e-5, 1.0)
    one.axhspan(1e-5, noise, color=PERI[2], alpha=0.8, linewidth=0, zorder=0.6)
    words(one, "noise of the runs", (0.03, 1.9e-5), SOFT, SIZE - 0.7, ha="left")
    for name in ORDER[:3]:
        m = method(name)
        some = sorted((r for r in found if r[0] == name), key=lambda r: r[1])
        some = [r for k, r in enumerate(some) if k == 0 or r[4] > 0.4 * noise]
        xs, ys = [r[1] for r in some], [max(r[2], 1.5e-5) for r in some]
        one.plot(xs, ys, color=m.colour, zorder=3)
        one.plot(xs, ys, zorder=5, **m.points(4.0))
    bird = next(r for r in found if r[0] == "bird-batches")
    one.plot([bird[1]], [bird[2]], zorder=6, **method("bird-batches").points(4.6))
    beside(one, "Bird", (bird[1], bird[2]), (0, 9), ha="center")
    third = min((r for r in found if r[0] == "hdsmc-3"), key=lambda r: r[1])
    arrow(one, (bird[1] - 0.03, bird[2]), (0.33, bird[2]), method("hdsmc-3").word, 0.9)
    words(one, "%.1f× faster" % (bird[1] / third[1]), (0.555, bird[2] * 2.1), method("hdsmc-3").word, SIZE - 0.2)
    plain(one, "x", [0, 0.2, 0.4, 0.6, 0.8])
    power(one, "y", -5, 0)
    one.set_xlabel("seconds of the card")
    title(one, "a", "error, a billion particles")
    names(one, ("nanbu", "hdsmc-2", "hdsmc-3"), (0.56, 0.92), gap=9.8)

    # A costly collision: Nanbu's way to the same error is a longer one.
    rows = costly()
    two.set_xscale("log")
    two.set_yscale("log")
    two.set_xlim(2.3, 420.0)
    two.set_ylim(2.5e-5, 1.0)
    nanbu, m = sorted((1e3 * t, e) for n, t, e in rows if n.startswith("nanbu")), method("nanbu")
    two.plot(*zip(*nanbu), color=m.colour, zorder=3)
    two.plot(*zip(*nanbu), zorder=5, **m.points(4.0))
    beside(two, "Nanbu", nanbu[0], (0, 9), m.word, ha="center")
    for (x, y), text in zip(nanbu[1:], ("in 16 parts", "in 160")):
        beside(two, text, (x, y), (5, 5) if text.endswith("parts") else (-3, 9), SOFT, SIZE - 0.8)
    bird = next(1e3 * t for n, t, _ in rows if n.startswith("bird"))
    two.axvline(bird, color=INK, linewidth=1.2, zorder=3)
    words(two, "Bird: no error\nof the step", (bird * 1.22, 0.42), INK, SIZE - 0.6, ha="left", linespacing=1.15)
    for name in ("hdsmc-2", "hdsmc-3"):
        t, e = next((1e3 * t, e) for n, t, e in rows if n == name)
        two.plot([t], [e], zorder=6, **method(name).points(4.6))
        beside(two, method(name).name, (t, e), (0, 9 if name == "hdsmc-3" else -9), method(name).word, ha="center")
        if name == "hdsmc-3":
            arrow(two, (nanbu[-1][0] * 0.86, e), (t * 1.22, e), method(name).word, 0.9)
            words(two, "%.0f× faster\nthan Nanbu for\nthe same error" % (nanbu[-1][0] / t), (19.0, e * 0.60), method(name).word, SIZE - 0.2, linespacing=1.15, ha="left", va="top")
    plain(two, "x", [3, 10, 30, 100, 300])
    power(two, "y", -4, 0)
    two.set_xlabel("milliseconds of the card")
    title(two, "b", "error, a costly collision")

    # Argon, its whole wave.
    three.set_xlim(45.0, 250.0)
    three.set_ylim(-1.35, 1.65)
    three.axhspan(-0.5, 0.5, color=PERI[2], alpha=0.7, linewidth=0, zorder=0.4)
    three.axhline(0.0, color=INK, linewidth=0.7, zorder=1)
    for name, _, seconds, value, _, _ in argon():
        three.plot([seconds], [100.0 * value], zorder=4, **method(name).points(4.0))
    words(three, "within half a percent", (246.0, -0.40), SOFT, SIZE - 0.7, ha="right")
    words(three, "Nanbu's step\nthins the gas", (96.0, -0.98), method("nanbu").word, SIZE - 0.5, ha="left", linespacing=1.15)
    plain(three, "x", [50, 100, 150, 200, 250])
    plain(three, "y", [-1, -0.5, 0, 0.5, 1, 1.5], ["−1%", "−0.5%", "0", "+0.5%", "+1%", "+1.5%"])
    names(three, ("bird-batches", "nanbu", "hdsmc-2", "hdsmc-3"), (0.045, 0.93), gap=9.8)
    three.set_xlabel("seconds of the card")
    title(three, "c", "error, a whole flow of argon")
    save(figure, "accuracy-time")


if __name__ == "__main__":
    main()
