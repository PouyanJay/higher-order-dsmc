"""The numbers and the one piece of algebra of Section 2.1 (the equation, the
Knudsen number and the collision fraction), and the Knudsen numbers that
Section 7 gives for its flows.

Run from paper/:  uv run python second/knudsen_check.py

Every check stops with an error if it fails. The last one is a control: the
same identity without the dummy collisions must fail.
"""

import json
import math
import os
import re

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, ok, shown):
    print(("ok    " if ok else "FAILS ") + name + ": " + shown)
    if not ok:
        raise SystemExit("a check failed: " + name)


# 1. The sentences on the Knudsen number and on the collision fraction.
most = math.exp(-1 / 10)
# Averaged over the speeds of a gas of Maxwell molecules in equilibrium: a molecule of the speed c flies as far as L
# without a collision with the probability exp(-(mean speed / c) / Kn), since its collision frequency is one.
speeds = np.linspace(1e-4, 12.0, 400001)
weight = speeds ** 2 * np.exp(-speeds ** 2 / 2)
weight /= weight.sum()
mean = (weight * speeds).sum()
across = (weight * np.exp(-(mean / speeds) / 10.0)).sum()
check("at Kn = 10 most molecules cross the flow without a collision", most > 0.9 and across > 0.85, "%.3f at the mean speed, %.3f over all speeds" % (most, across))
few = (weight * np.exp(-(mean / speeds) / 0.01)).sum()
check("control: at Kn = 0.01 hardly any does", few < 1e-3, "%.1e" % few)


def more_than_once(zeta):
    """Of the molecules that collide in a step, the share that does so more
    than once, when the collisions come at random at one rate (Poisson)."""
    none, once = math.exp(-zeta), zeta * math.exp(-zeta)
    return (1 - none - once) / (1 - none)


check("one in seven at 0.3", round(1 / more_than_once(0.3)) == 7, "%.4f, one in %.2f" % (more_than_once(0.3), 1 / more_than_once(0.3)))
check("four in ten at 1", round(10 * more_than_once(1.0)) == 4, "%.4f" % more_than_once(1.0))
check("steps to cross the flow at Kn = 0.01", (round(1 / (0.1 * 0.01)), round(1 / (0.5 * 0.01))) == (1000, 200), "1000 at 0.1, 200 at 0.5")


# 2. The bound and the dummy collisions: n Lambda [G(f,f) - f] = P(f,f) - nu f,
# in a gas of a few velocities with any rates and any outcomes of a collision.
def model(states, seed):
    rng = np.random.default_rng(seed)
    rate = rng.uniform(0.2, 1.0, (states, states))
    rate = (rate + rate.T) / 2  # sigma_T c_r of a pair
    out = rng.uniform(size=(states, states, states))
    out /= out.sum(axis=2, keepdims=True)  # where the first of a pair goes
    f = rng.uniform(size=states)
    return rate, out, f / f.sum()


def gain_and_loss(f, rate, out, n):
    gain = n * np.einsum("ij,i,j,ijk->k", rate, f, f, out)
    frequency = n * rate @ f
    return gain, frequency


def met(g, h, rate, out, bound, dummy=True):
    first = 0.5 * (np.einsum("ij,i,j,ijk->k", rate / bound, g, h, out) + np.einsum("ij,i,j,ijk->k", rate / bound, h, g, out))
    if not dummy:
        return first
    left = 1 - rate / bound
    return first + 0.5 * (g * (left @ h) + h * (left @ g))


worst, worst_control, worst_number = 0.0, 1.0, 0.0
for seed in range(40):
    rate, out, f = model(6, seed)
    n = 0.5 + seed / 10
    bound = rate.max() * (1 + seed / 20)
    gain, frequency = gain_and_loss(f, rate, out, n)
    right = gain - frequency * f
    worst = max(worst, np.abs(n * bound * (met(f, f, rate, out, bound) - f) - right).max())
    worst_control = min(worst_control, np.abs(n * bound * (met(f, f, rate, out, bound, dummy=False) - f) - right).max())
    g = np.random.default_rng(1000 + seed).uniform(size=6)
    worst_number = max(worst_number, abs(met(f, g, rate, out, bound).sum() - f.sum() * g.sum()))
check("the bracket of the collision step is n Lambda [G(f,f) - f]", worst < 1e-12, "largest difference %.1e in 40 gases" % worst)
check("a meeting neither makes nor loses a particle", worst_number < 1e-12, "largest difference %.1e" % worst_number)
check("control: without the dummy collisions the identity fails", worst_control > 1e-3, "smallest difference %.1e" % worst_control)


# The example of the bound in Section 2.1: hard spheres, the bound set for a closing speed of eight thermal speeds.
# A pair that has met collides with the probability sigma_T c_r / Lambda, which for hard spheres is c_r over that speed.
# The thermal speed is sqrt(RT). In a gas in equilibrium the relative velocity of a pair has the spread sqrt(2RT) in each
# direction, so the share of the pairs that close faster than k thermal speeds is that of a Maxwell speed above k / sqrt(2).


def share_above(k):
    z = k / math.sqrt(2.0)
    return math.erfc(z / math.sqrt(2.0)) + math.sqrt(2.0 / math.pi) * z * math.exp(-0.5 * z * z)


with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "gpu", "gases.py")) as source:
    text = source.read()
fastest = float(re.search(r"^FASTEST = ([0-9.]+)$", text, flags=re.M).group(1))
check("the runs count their pairs for a closing speed of eight thermal speeds", fastest == 8.0, "FASTEST = %g in gpu/gases.py" % fastest)
shares = [speed / fastest for speed in (4.0, 2.0)]
check("hard spheres at a bound of eight: half of the meetings at four, a quarter at two", shares == [0.5, 0.25], "%.2f and %.2f" % tuple(shares))
check("control: a pair above the bound would need a probability above one", 12.0 / fastest > 1, "%.2f at twelve" % (12.0 / fastest))
check("eight thermal speeds is a bound of a gas in equilibrium, but for one pair in a million", share_above(fastest) < 1e-6, "%.1e of the pairs close faster" % share_above(fastest))
check("control: four thermal speeds would be no bound", not share_above(4.0) < 1e-6, "%.1f%% of the pairs close faster" % (100 * share_above(4.0)))


# 3. The flows of Section 7, from the stored runs.
def stored(name):
    with open(os.path.join(ROOT, "results", name + ".json")) as file:
        out = json.load(file)
    return out.get("ok", out)


wall = stored("test-10-maxwell-molecules")
deep = wall["parameters"]["length"] / wall["parameters"]["mean_free_path"]
thick = float(re.search(r"moving layer is ([0-9.]+) mean free paths thick", " ".join(wall["notes"])).group(1))
check("the wall: the gas is 44 mean free paths deep", round(deep) == 44, "%.2f" % deep)
check("the wall: Kn = 0.11 on the layer at the end", round(1 / thick, 2) == 0.11, "layer %.1f, Kn %.3f" % (thick, 1 / thick))
check("the wall: about 30 steps across the layer at a collision fraction of 0.3", round(thick / 0.3, -1) == 30, "%.1f" % (thick / 0.3))

gap = stored("test-11")["parameters"]["gap_in_mean_free_paths"]
check("the vortices: a gap of 64 mean free paths, Kn = 0.016", round(gap) == 64 and round(1 / gap, 3) == 0.016, "%.1f, Kn %.4f" % (gap, 1 / gap))

mean_speed = math.sqrt(8 / math.pi)  # of a molecule of unit mass at unit temperature
own = {}
for name, radii, numbers in (("test-12", (43, 13), (0.023, 0.076)), ("test-12-fast", (17, 5), None)):
    run = stored(name)
    p = run["parameters"]
    rates = [float(x) for x in re.search(r"collision rates ([0-9.]+), ([0-9.]+) and ([0-9.]+)", run["notes"][0]).groups()]
    # In equal parts, at unit number density: an atom of argon meets argon and helium.
    path_argon = mean_speed / math.sqrt(p["mass_of_argon"]) / (0.5 * rates[0] + 0.5 * rates[1])
    path_helium = mean_speed / math.sqrt(p["mass_of_helium"]) / (0.5 * rates[1] + 0.5 * rates[2])
    in_argon, in_helium = p["radius"] / path_argon, p["radius"] / path_helium
    ok = (round(in_argon), round(in_helium)) == radii
    if numbers:
        ok = ok and (round(1 / in_argon, 3), round(1 / in_helium, 3)) == numbers
    own[name] = (1 / in_argon, 1 / in_helium)
    check("the mixture (%s): the radius in mean free paths" % name, ok, "argon %.1f (Kn %.3f), helium %.1f (Kn %.3f)" % (in_argon, 1 / in_argon, in_helium, 1 / in_helium))

# The opening of Section 7 says "between about 0.01 and 0.25" and "from four to a hundred mean free paths across".
# The two ends are the labels that the thesis of Lofthouse gives the cylinder; they are typed here, not computed
# (with the mean free path of Section 2.1 the cylinder is 0.23, 0.046 and 0.0092 on its diameter, hence "about").
# What this check can fail on: a flow of ours whose Knudsen number lies outside the labels.
LABELS = (0.01, 0.25)
ours = {"the wall": 1 / thick, "the vortices": 1 / gap, "argon, as filled": own["test-12"][0], "helium, as filled": own["test-12"][1],
        "argon, the figure": own["test-12-fast"][0], "helium, the figure": own["test-12-fast"][1]}
outside = [name for name, number in ours.items() if not LABELS[0] <= number <= LABELS[1]]
check("the flows: every Knudsen number of ours lies between the labels of the cylinder, 0.01 and 0.25",
      not outside, "ours run from %.3f to %.3f" % (min(ours.values()), max(ours.values())))

print("all checks passed")
