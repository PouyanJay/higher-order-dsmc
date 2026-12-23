"""The checks of a gas of molecules that turn (kernels.h, molecule_force.py,
gases.py), which come before any of its runs: that

  * the far pull of two sites is taken away near them as the formula
    says, to the last digits, also where the formula written as it stands
    would lose its digits, against the same sum in fifty digits;
  * the energy of two molecules by the kernels is that of the formula
    written out in Python, the push is its slope along the line between
    the two, and the twist on each rod is its slope as the rod is turned;
    a constant of the force that is a thousandth off is seen;
  * a path keeps the energy to the square of its stride and better at its
    end, keeps the turning of the whole pair and the length of both axes,
    comes back when it is run backwards, and ends with the same bits when
    it is left part-way and gone on with;
  * pairs of a gas at rest pass the test as often as their speed over the
    bound says, a pair that is turned down is not touched, and a pair that
    is made keeps its momentum and its energy, of the flight and the
    turning together;
  * a flow is started with its turning at the temperature of its flight,
    in every direction alike, and a wall that sends a molecule back gives
    it a turning of the temperature of the wall, and a mirror none;
  * the collisions of a flow keep the momentum and the energy;
  * Bird's scheme in batches and the rounds leave the same gas, bit for
    bit, however they are made, with the slow pairs waited for or carried;
  * (long) a gas whose turning starts cold ends with its flight and its
    turning at one temperature, three fifths of that of its flight at the
    start, and a shock wave has the two ends of the laws of Rankine and
    Hugoniot for a gas with the heats in the ratio 7 to 5;
  * for nitrogen and carbon dioxide, once their constants are typed in
    (molecule_force.py): the energies that the supplement of the paper
    prints are given to their last digit, every constant a ten-thousandth
    off is seen in them, and the deepest place of the well is the one
    that the paper of the force prints.

Every check is made with the made-up rotor of molecule_force.py, which has
every kind of term and is no gas of nature; those of nitrogen and carbon
dioxide are made beside it when their constants are in, and it is said
when they are not.

Run as `python molecule_checks.py [particles] [long]` for the laptop, with
a Python that has numpy (that of the paper's folder has it): there it
finds mistakes in the machinery, and gives no number for a paper.
"""

import decimal
import math
import sys

import numpy as np

import flow
import gases
import molecule_force
import shock
from checks import Report
from flow import DIFFUSE, PERIODIC, SPECULAR, TESTED_BATCHES, WAYS_OF_THE_BATCHES, Flow, totals, turning_of
from flow_checks import check_the_same_gas
from path_checks import check_the_carried


def _note(report, text):
    """A line that is no check: it is kept with them, and counts for
    nothing."""
    line = "note  " + text
    report.lines.append(line)
    report.say(line)


def _directions(rng, count):
    """Every direction as likely."""
    v = rng.normal(size=(count, 3))
    return v / np.linalg.norm(v, axis=1)[:, None]


def _beside(rng, d):
    """For each direction, one at right angles to it, anywhere on its
    round."""
    other = _directions(rng, len(d))
    other -= (other * d).sum(1)[:, None] * d
    return other / np.linalg.norm(other, axis=1)[:, None]


def _with(gas, molecule=None, **more):
    """The gas again, with another molecule or other numbers."""
    of = {"reach": gas.reach, "stride": gas.stride, "fades_from": gas.fades_from / gas.reach, "diameter": gas.diameter}
    of.update(more)
    return gases.MoleculesFollowed(molecule or gas.molecule, gas.kelvin, **of)


# ----------------------------------------------------- two sites, on paper


def _by_many_digits(b, c6, c8, distance):
    """-f6(b R) C6 / R^6 - f8(b R) C8 / R^8 and what pulls the two sites,
    minus its slope, in fifty digits."""
    D = decimal.Decimal
    r, x = D(distance), D(b) * D(distance)
    energy = pull = D(0)
    for n, c in ((6, c6), (8, c8)):
        if not c:
            continue
        term, total = D(1), D(1)
        for k in range(1, n + 1):
            term *= x / k
            total += term
        damping = 1 - (-x).exp() * total
        # The slope of f_n is exp(-x) x^n / n!.
        slope = (-x).exp() * term * D(b)
        energy -= damping * D(c) / r**n
        pull += slope * D(c) / r**n - n * damping * D(c) / r ** (n + 1)
    return energy, pull


def check_the_damping(make, report):
    """One site on each molecule, with the far pull alone, and a damping
    so slow that its argument runs from 0.3 to 1.4: under one the kernels
    add up the rest of the series, and from one on they take the sum from
    one."""
    decimal.getcontext().prec = 50
    b, c6, c8 = 0.12, 1.3e5, 7.0e5
    one = molecule_force.Molecule(
        "one site", [(14.0, -0.5), (14.0, 0.5)], [(0.0, "site")], {"site": 0.0},
        {("site", "site"): (0.0, 0.0, b, c6, c8)}, 1.0, made_up=True,
    )
    gas = gases.MoleculesFollowed(one, 300.0, fades_from=0.995, diameter=3.7)
    backend = make(16)
    backend.set_gas(gas.numbers())
    distances = [2.5 + 9.3 * i / 199.0 for i in range(200)]
    places = np.array([[0.0, 0.0, r, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0] for r in distances])
    out = np.asarray(backend.pull_of_molecules(places))
    worst = {"under": 0.0, "from": 0.0}
    naive = 0.0
    for r, row in zip(distances, out):
        energy, pull = _by_many_digits(b, c6, c8, r)
        # Near where the argument is 1.2 the two parts of the slope take
        # each other away, so it is held against the size of one of them.
        size = abs(pull) + 6 * abs(energy) / decimal.Decimal(r)
        off = max(abs(decimal.Decimal(float(row[0])) / energy - 1), abs(decimal.Decimal(float(row[3])) - pull) / size)
        key = "under" if b * r < 1.0 else "from"
        worst[key] = max(worst[key], float(off))
        if b * r < 1.0:
            # What the formula written as it stands gives there.
            plain = -molecule_force.damping(b * r, 6) * c6 / r**6 - molecule_force.damping(b * r, 8) * c8 / r**8
            naive = max(naive, float(abs(decimal.Decimal(plain) / energy - 1)))
    del backend
    report.check(
        worst["under"] < 1e-12 and worst["from"] < 1e-9 and naive > 100.0 * worst["under"],
        "the far pull of two sites, taken away near them: the energy and its slope by the kernels are those of the sum in fifty digits to %.1e where the argument of the damping is under one and to %.1e from one on; the formula as it stands is off by %.1e under one"
        % (worst["under"], worst["from"], naive),
    )


# ------------------------------------------------------------- the force


def _places(count, seed, reach, nearest=2.6):
    """Two molecules anywhere within reach of each other, every direction
    of each axis as likely: the centre of the first as the second sees it,
    and the two axes."""
    rng = np.random.default_rng(seed)
    r = _directions(rng, count) * rng.uniform(nearest, 0.995 * reach, size=(count, 1))
    return np.hstack([r, _directions(rng, count), _directions(rng, count)])


def _slopes(gas, place, h=1e-4):
    """Of the energy of the formula, by differences: what pushes the first
    molecule, and what twists each of the two."""
    molecule = gas.molecule

    def energy(r, a, b):
        return molecule.faded(r, a, b, gas.reach, gas.fades_from)

    r, a, b = place[:3], place[3:6], place[6:9]
    push, first, second = np.zeros(3), np.zeros(3), np.zeros(3)
    for k in range(3):
        step = np.zeros(3)
        step[k] = h
        push[k] = -(energy(r + step, a, b) - energy(r - step, a, b)) / (2.0 * h)
        # The axis turned by a little about the axis k, to both sides.
        for axis, twist in ((a, first), (b, second)):
            turned = [axis + sign * np.cross(step, axis) for sign in (1.0, -1.0)]
            turned = [t / np.linalg.norm(t) for t in turned]
            if axis is a:
                twist[k] = -(energy(r, turned[0], b) - energy(r, turned[1], b)) / (2.0 * h)
            else:
                twist[k] = -(energy(r, a, turned[0]) - energy(r, a, turned[1])) / (2.0 * h)
    return push, first, second


def _off_the_formula(backend, gas, places, of_the_kernels=None):
    """How far the kernels are from the formula at some places: in the
    energy, in the push and in the twists, each over its size there."""
    backend.set_gas((of_the_kernels or gas).numbers())
    out = np.asarray(backend.pull_of_molecules(places))
    molecule = gas.molecule
    energy = push = twist = 0.0
    for place, row in zip(places, out):
        formula = molecule.faded(place[:3], place[3:6], place[6:9], gas.reach, gas.fades_from)
        energy = max(energy, abs(row[0] - formula) / (abs(formula) + 1e-3 * molecule.depth))
        f, ta, tb = _slopes(gas, place)
        a, b = place[3:6], place[6:9]
        push = max(push, np.abs(row[1:4] - f).max() / (np.abs(f).max() + 1e-3 * molecule.depth / gas.reach))
        for axis, sums, slope in ((a, row[4:7], ta), (b, row[7:10], tb)):
            twist = max(twist, np.abs(np.cross(axis, sums) - slope).max() / (np.abs(slope).max() + 1e-3 * molecule.depth))
    return energy, push, twist


def check_the_force(make, report, gas, count=300):
    backend = make(16)
    places = _places(count, 11, gas.reach)
    energy, push, twist = _off_the_formula(backend, gas, places)
    # The same comparison, with the kernels given a force that is a
    # thousandth off in one constant: it is to see that.
    pairs = dict(gas.molecule.pairs)
    key = max(pairs, key=lambda k: pairs[k][3])
    pairs[key] = pairs[key][:3] + (1.001 * pairs[key][3],) + pairs[key][4:]
    m = gas.molecule
    # (With the charges counted as the molecule counts them, so that the
    # one constant is all that differs.)
    changed = molecule_force.Molecule(m.name, m.atoms, m.sites, m.charges, pairs, m.depth, m.well, m.viscosities, m.made_up, m.coulomb)
    seen = _off_the_formula(backend, gas, places, _with(gas, changed))[0]
    # At the reach the energy and the push are nothing, with no jump.
    edge = np.hstack([places[:, :3] / np.linalg.norm(places[:, :3], axis=1)[:, None] * gas.reach * (1.0 - 1e-7), places[:, 3:]])
    backend.set_gas(gas.numbers())
    at_the_edge = np.abs(np.asarray(backend.pull_of_molecules(edge))[:, :4]).max() / gas.molecule.depth
    del backend
    # The energy is held to 1e-8 of its size, where it was held to 1e-9
    # until 20 December 2026. The charges of the sites make terms of ten
    # million kelvin that add up to less than one, so one rounding of the
    # sum is 1e-9 kelvin for nitrogen and 4e-9 for carbon dioxide, and
    # where the energy is nothing the size is a thousandth of the well:
    # 0.16 and 0.72 kelvin. Held against the sum in fifty digits at 1500
    # other places, the kernels are 8.1e-10 off for nitrogen and 1.4e-9
    # for carbon dioxide, and the formula in Python 7.4e-10 and 1.9e-9:
    # the old limit was nearer than the arithmetic can come, and nitrogen
    # met it at these 300 places (6.1e-10) and not at 3000 others (2.0e-9).
    # A constant that is a thousandth off moves the energy by ten thousand
    # times the new limit and more.
    report.check(
        energy < 1e-8 and push < 2e-5 and twist < 1e-4 and seen > 1e-6 and at_the_edge < 1e-12,
        "%s, at %d places within reach: the energy of two molecules by the kernels is that of the formula to %.1e, the push is its slope to %.1e and the twists to %.1e, by differences; a constant of the force a thousandth off moves the energy by %.1e; at the reach the energy and the push are %.0e of the depth of the well"
        % (gas.molecule.name, count, energy, push, twist, seen, at_the_edge),
    )


def check_the_printed_well(report, molecule):
    """The deepest place of the well, looked for from the printed one."""
    distance, first, second, between, depth = molecule.well
    at, found = molecule.deepest()
    report.check(
        abs(found - depth) < 0.02 and abs(at[0] - distance) < 3e-4 and abs(at[1] - first) < 0.03 and abs(at[2] - second) < 0.03
        and abs(molecule.depth - found) < 0.02,
        "%s: the well is %.2f kelvin deep, with the centres %.4f angstrom apart and the axes at %.2f and %.2f degrees to the line between them; printed are %.2f kelvin, %.4f angstrom and %.2f degrees"
        % (molecule.name, found, at[0], at[1], at[2], depth, distance, first),
    )


def check_the_printed_energies(report, molecule):
    """The energies that the supplement of the paper prints for its fitted
    force, at the places kept in molecule_force.py: the constants as they
    are typed in give them to the last digit, and each constant, a
    ten-thousandth off, is seen in one of them."""
    half_a_digit = 0.00055

    def off(other):
        return max(abs(other.energy_at(*row[:4]) - row[4]) for row in molecule.energies)

    def changed(sites=None, charges=None, pairs=None):
        return molecule_force.Molecule(
            molecule.name, molecule.atoms, sites or molecule.sites, charges or molecule.charges, pairs or molecule.pairs,
            molecule.depth, coulomb=molecule.coulomb,
        )

    worst = off(molecule)
    tried, seen = 0, 0
    by = 1.0001
    for kinds, numbers in molecule.pairs.items():
        for k, number in enumerate(numbers):
            if number != 0.0:
                pairs = dict(molecule.pairs)
                pairs[kinds] = numbers[:k] + (number * by,) + numbers[k + 1 :]
                tried += 1
                seen += off(changed(pairs=pairs)) > 3.0 * half_a_digit
    for kind in molecule.kinds:
        if any(z != 0.0 for z, k in molecule.sites if k == kind):
            tried += 1
            seen += off(changed(sites=[(z * by if k == kind else z, k) for z, k in molecule.sites])) > 3.0 * half_a_digit
    # A charge that is off, with another kind taking up the rest, so that
    # the molecule still has no charge in all.
    count = {kind: sum(1 for _, k in molecule.sites if k == kind) for kind in molecule.kinds}
    for kind in molecule.kinds[:-1]:
        other = molecule.kinds[-1]
        charges = dict(molecule.charges)
        charges[kind] *= by
        charges[other] -= (charges[kind] - molecule.charges[kind]) * count[kind] / count[other]
        tried += 1
        seen += off(changed(charges=charges)) > 3.0 * half_a_digit
    report.check(
        worst < half_a_digit and seen == tried,
        "%s: the %d energies kept from the supplement of its paper are given by the constants as typed in to %.1e kelvin, where the last digit printed is a thousandth; of %d constants each a ten-thousandth off, %d are seen in them"
        % (molecule.name, len(molecule.energies), worst, tried, seen),
    )


# --------------------------------------------------------------- the paths


def pairs_coming_in(gas, count, seed):
    """Pairs of molecules as they come within reach of each other in a gas
    at rest, in the eighteen numbers of a path (kernels.h), and the energy
    of each in kelvin. A pair that meets has an energy of its flight that
    is spread as that of two ways and a half, and each turning has that of
    two ways."""
    rng = np.random.default_rng(seed)
    inertia = gas.molecule.inertia_over_the_reduced_mass
    along = _directions(rng, count)
    flight = gas.well * rng.gamma(2.0, 1.0, count)
    impact = gas.reach * np.sqrt(rng.uniform(size=count))
    r = impact[:, None] * _beside(rng, along) - np.sqrt(gas.reach**2 - impact**2)[:, None] * along
    v = np.sqrt(2.0 * flight)[:, None] * along
    a, b = _directions(rng, count), _directions(rng, count)
    of_the_first, of_the_second = (gas.well * rng.exponential(1.0, count) for _ in range(2))
    wa = np.sqrt(2.0 * of_the_first / inertia)[:, None] * _beside(rng, a)
    wb = np.sqrt(2.0 * of_the_second / inertia)[:, None] * _beside(rng, b)
    return np.hstack([r, v, a, b, wa, wb]), flight + of_the_first + of_the_second


def _moving(states, inertia):
    """The energy of what moves, and the turning of the whole pair about
    its centre."""
    v, wa, wb = states[:, 3:6], states[:, 12:15], states[:, 15:18]
    energy = 0.5 * (v * v).sum(1) + 0.5 * inertia * ((wa * wa).sum(1) + (wb * wb).sum(1))
    return energy, np.cross(states[:, :3], v) + inertia * (wa + wb)


def _held(backend, states):
    """The energy of where the two are."""
    return np.asarray(backend.pull_of_molecules(np.hstack([states[:, :3], states[:, 6:12]])))[:, 0]


def _in_pieces(backend, states, energies, budget):
    """Paths left after `budget` steps and gone on with, to their end."""
    states = np.array(states)
    steps = np.zeros(len(states), dtype=np.int64)
    left = np.arange(len(states))
    while len(left):
        out, taken = backend.paths_of_molecules(states[left], energies[left], budget)
        taken = np.asarray(taken)
        states[left] = np.asarray(out)
        steps[left] += np.abs(taken)
        left = left[taken < 0]
    return states, steps


def check_the_paths(make, report, gas, count=300, part_way=300):
    backend = make(16)
    inertia = gas.molecule.inertia_over_the_reduced_mass
    starts, energies = pairs_coming_in(gas, count, 13)
    most = int(64 * 2.0 * gas.reach / gas.stride)
    found = {}
    for stride in (gas.stride, 2.0 * gas.stride):
        backend.set_gas(_with(gas, stride=stride).numbers())
        ends, steps = backend.paths_of_molecules(starts, energies)
        ends, steps = np.asarray(ends), np.asarray(steps)
        moving, turning = _moving(ends, inertia)
        at_the_end = np.abs(moving / energies - 1.0)
        # Part-way, where the two are close: the same time at both strides.
        budget = max(1, int(round(part_way * gas.stride / stride)))
        middle, taken = backend.paths_of_molecules(starts, energies, budget)
        middle, taken = np.asarray(middle), np.asarray(taken)
        inside = taken < 0
        in_the_middle = np.abs((_moving(middle, inertia)[0] + _held(backend, middle)) / energies - 1.0)[inside]
        found[stride] = (ends, steps, at_the_end, in_the_middle, turning, int(inside.sum()))
    ends, steps, at_the_end, in_the_middle, turning, inside = found[gas.stride]
    coarse = found[2.0 * gas.stride]
    cut_off = int(((steps <= 0) | (steps >= most)).sum())
    order = coarse[3].mean() / in_the_middle.mean()
    report.check(
        cut_off == 0 and at_the_end.max() < 1e-6 and coarse[2].mean() > 2.0 * at_the_end.mean() and 2.5 < order < 6.5,
        "%s, %d paths of pairs that meet in it, at a stride of %.3f angstrom: %.0f steps on average and %d at the most, none cut off; part-way, %d of them within reach, the energy is off by %.1e of itself on average, and by %.1f times that at twice the stride; at its end a path is off by %.1e at the worst, and by %.0f times as much on average at twice the stride"
        % (
            gas.name, count, gas.stride, steps.mean(), steps.max(), inside, in_the_middle.mean(), order,
            at_the_end.max(), coarse[2].mean() / at_the_end.mean(),
        ),
    )

    backend.set_gas(gas.numbers())
    before = _moving(starts, inertia)[1]
    size = np.linalg.norm(starts[:, :3], axis=1) * np.linalg.norm(starts[:, 3:6], axis=1) + inertia * (
        np.linalg.norm(starts[:, 12:15], axis=1) + np.linalg.norm(starts[:, 15:18], axis=1)
    )
    kept = (np.abs(turning - before).max(1) / size).max()
    axes = max(
        np.abs(np.linalg.norm(ends[:, 6:9], axis=1) - 1.0).max(), np.abs(np.linalg.norm(ends[:, 9:12], axis=1) - 1.0).max(),
        np.abs((ends[:, 6:9] * ends[:, 12:15]).sum(1)).max() / np.linalg.norm(starts[:, 12:15], axis=1).max(),
    )
    report.check(
        kept < 1e-11 and axes < 1e-11,
        "the turning of the whole pair about its centre is kept along a path to %.1e of itself, and each axis keeps its length and stays at right angles to its turning to %.1e"
        % (kept, axes),
    )

    # Backwards: what moves is turned about, and the path followed again.
    back = np.array(ends)
    back[:, 3:6] *= -1.0
    back[:, 12:18] *= -1.0
    home, again = backend.paths_of_molecules(back, energies)
    home, again = np.asarray(home), np.asarray(again)
    speed = np.linalg.norm(starts[:, 3:6], axis=1)
    turns = np.linalg.norm(starts[:, 12:15], axis=1) + np.linalg.norm(starts[:, 15:18], axis=1)
    off = np.maximum(
        np.abs(home[:, 3:6] + starts[:, 3:6]).max(1) / speed,
        np.abs(home[:, 12:18] + starts[:, 12:18]).max(1) / turns,
    )
    off.sort()
    report.check(
        off[len(off) // 2] < 1e-11 and off[(99 * len(off)) // 100 - 1] < 1e-7 and abs(int(again.sum()) - int(steps.sum())) <= len(steps),
        "run backwards, a path comes back to the velocity and the two turnings that it began with: to %.1e for half of them, %.1e for 99 in a hundred and %.1e at the worst, in the steps it took"
        % (off[len(off) // 2], off[(99 * len(off)) // 100 - 1], off[-1]),
    )

    same = True
    for budget in (7, 100, 333):
        pieces, taken = _in_pieces(backend, starts, energies, budget)
        same = same and np.array_equal(pieces, ends) and np.array_equal(taken, steps)
    del backend
    report.check(
        same,
        "a path that is left after 7, 100 or 333 steps and gone on with ends with the same bits, in the same steps, as one that is followed to its end at once",
    )


# ---------------------------------------------------------- the collisions


def _at_rest(gas, particles, zeta=0.3, low=(PERIODIC, 0.0, 1.0), high=(PERIODIC, 0.0, 1.0), flies=True, layers=20):
    per_cell = max(40, min(3000, particles // (2 * layers)))
    copies = max(1, particles // (layers * per_cell))
    return flow.gas_at_rest(copies, layers, per_cell, zeta, low, high, gas=gas, flies=flies)


def check_the_collisions(make, report, gas, particles):
    """The particles 2p and 2p + 1 of a gas at rest as the pair p, by the
    function that every scheme makes its collisions with."""
    gap = _at_rest(gas, particles)
    backend = make(gap.particles)
    Flow(backend, gap, "bird-cells", seed=61)
    pairs = gap.particles // 2
    before = np.array(backend.numbers_of_the_particles())
    steps = np.asarray(backend.pairs_of_molecules(pairs))
    after = np.array(backend.numbers_of_the_particles())
    del backend
    first, second = before[0::2], before[1::2]
    then_first, then_second = after[0::2], after[1::2]
    speed = np.linalg.norm(first[:, :3] - second[:, :3], axis=1)
    chance = np.minimum(1.0, speed / gas.numbers(gap.hottest)[2])
    made = steps > 0
    scatter = math.sqrt((chance * (1.0 - chance)).sum()) / pairs
    untouched = np.array_equal(first[~made], then_first[~made]) and np.array_equal(second[~made], then_second[~made])
    changed = ((first[made] != then_first[made]).any(1) & (second[made] != then_second[made]).any(1)).all()
    momentum = np.abs(first[made, :3] + second[made, :3] - then_first[made, :3] - then_second[made, :3]).max()
    energy = lambda one, other: 0.5 * ((one * one).sum(1) + (other * other).sum(1))
    kept = np.abs(energy(then_first[made], then_second[made]) / energy(first[made], second[made]) - 1.0).max()
    # What goes from the flight to the turning, pair by pair, is not small.
    passed_on = np.abs((then_first[made, 3:] ** 2).sum(1) + (then_second[made, 3:] ** 2).sum(1)
                       - (first[made, 3:] ** 2).sum(1) - (second[made, 3:] ** 2).sum(1)).mean() * 0.5
    report.check(
        abs(made.mean() - chance.mean()) < 4.0 * scatter and untouched and bool(changed) and momentum < 1e-13 and kept < 1e-12
        and passed_on > 1e-3,
        "%d pairs of %s: %.5f pass the test, against %.5f for their speeds over the bound (%+.1f scatters); a pair that is turned down is not touched; one that is made takes %.0f steps of its path on average, keeps its momentum to %.0e and its energy to %.0e, and passes %.3f of the temperature between its flight and its turning on average"
        % (pairs, gas.name, made.mean(), chance.mean(), (made.mean() - chance.mean()) / scatter, steps[made].mean(), momentum, kept, passed_on),
    )


def check_the_start(make, report, gas, particles):
    gap = _at_rest(gas, particles)
    backend = make(gap.particles)
    Flow(backend, gap, "bird-cells", seed=71)
    rows = np.array(backend.numbers_of_the_particles())
    by_the_sums = turning_of(backend.sums())
    del backend
    n = len(rows)
    energy = 0.5 * (rows[:, 3:] ** 2).sum(1)
    flight = 0.5 * (rows[:, :3] ** 2).sum(1)
    mean = (energy.mean() - 1.0) * math.sqrt(n)
    over_one = ((energy > 1.0).mean() - math.exp(-1.0)) / math.sqrt(math.exp(-1.0) * (1.0 - math.exp(-1.0)) / n)
    squares = rows[:, 3:] ** 2
    sides = np.abs((squares.mean(0) - 2.0 / 3.0) / (squares.std(0) / math.sqrt(n))).max()
    together = ((energy - energy.mean()) * (flight - flight.mean())).mean() / (energy.std() * flight.std()) * math.sqrt(n)
    report.check(
        abs(mean) < 4.0 and abs(over_one) < 4.0 and sides < 4.5 and abs(together) < 4.0
        and abs(by_the_sums["turning"] - energy.mean()) < 1e-11 and abs(by_the_sums["flight"] - 2.0 * flight.mean() / 3.0) < 1e-11,
        "the start of %d molecules: the turning has the temperature %.4f (%+.1f scatters from one), %.4f of the molecules have more than that energy (%+.1f scatters from 1/e), it lies to every side alike (%.1f scatters at the worst) and has nothing to do with the flight (%+.1f scatters); the sums of the kernels give the two temperatures of the particles"
        % (n, energy.mean(), mean, (energy > 1.0).mean(), over_one, sides, together),
    )


def check_the_walls(make, report, gas, particles):
    """Flight alone, from a turning of nothing: a molecule turns if a wall
    has sent it back, and then as the temperature of that wall has it. A
    mirror gives it nothing."""
    hot = 1.5
    found = []
    for high in ((DIFFUSE, -0.4, hot), (SPECULAR, 0.0, 1.0)):
        gap = _at_rest(gas, particles, zeta=1.2, low=(DIFFUSE, 0.4, hot), high=high, layers=4)
        backend = make(gap.particles)
        Flow(backend, gap, "bird-cells", seed=73)
        backend.warm_the_turning(0.0)
        for step in range(1, 61):
            backend.move(step)
        rows = np.array(backend.numbers_of_the_particles())
        del backend
        energy = 0.5 * (rows[:, 3:] ** 2).sum(1)
        sent = energy > 0.0
        n = int(sent.sum())
        mean = (energy[sent].mean() / hot - 1.0) * math.sqrt(n)
        over = ((energy[sent] > hot).mean() - math.exp(-1.0)) / math.sqrt(math.exp(-1.0) * (1.0 - math.exp(-1.0)) / n)
        found.append((sent.mean(), energy[sent].mean(), mean, over))
    two, one = found
    report.check(
        all(abs(f[2]) < 4.0 and abs(f[3]) < 4.0 for f in found) and 0.1 < one[0] < two[0] < 1.0,
        "flight alone, from no turning, between two walls at the temperature %.1f: after 60 steps %.3f of the molecules turn, with the temperature %.4f (%+.1f scatters from that of the walls, and %+.1f in the share over it); with a mirror in the place of one wall %.3f turn, with %.4f (%+.1f and %+.1f)"
        % (hot, two[0], two[1], two[2], two[3], one[0], one[1], one[2], one[3]),
    )


WAYS = (
    ("bird-cells", None, 0.3), ("bird-batches", (True, 0, False), 0.3), ("bird-batches", TESTED_BATCHES, 0.3),
    ("hdsmc-2", "slots", 0.3), ("hdsmc-3", "tested", 0.3), ("hdsmc-3", "cells", 0.3), ("hdsmc-3", "unwaited 0.5", 0.3),
    ("hdsmc-2-5", "unwaited 1.5", 2.4), ("hdsmc-3-6", "tested", 2.4), ("hdsmc-3-6", "unwaited 0.3", 2.4),
)


def check_what_is_kept(make, report, gas, particles):
    worst = (0.0, "")
    passed_on = 0.0
    for name, how, zeta in WAYS:
        gap = _at_rest(gas, particles, zeta=zeta, low=(DIFFUSE, 0.3, 1.2), high=(DIFFUSE, -0.3, 0.8))
        backend = make(gap.particles)
        f = Flow(backend, gap, name, seed=53, how=how)
        for _ in range(2):
            kept = []
            f.step(between=lambda: kept.append(backend.sums()))
            a, b = kept[0], backend.sums()
            off = max(
                [abs(x - y) for x, y in zip(totals(a)["velocity"], totals(b)["velocity"])]
                + [abs(turning_of(b)["energy"] / turning_of(a)["energy"] - 1.0)]
            )
            passed_on = max(passed_on, abs(turning_of(b)["turning"] - turning_of(a)["turning"]))
            if off > worst[0]:
                worst = (off, name)
        del backend
    report.check(
        worst[0] < 1e-12 and passed_on > 1e-5,
        "the collisions of %s keep the momentum and the energy of a flow, of the flight and the turning together, in %d ways of making them (the worst is off by %.1e), while the turning alone moves by up to %.1e"
        % (gas.name, len(WAYS), worst[0], passed_on),
    )


# ------------------------------------------------------------ long checks


def check_the_cold_turning(make, report, gas, particles, time=25.0):
    """No flight: the turning starts at nothing, and the collisions share
    the energy out among the five ways that a rod holds it."""
    gap = _at_rest(gas, particles, flies=False)
    found = []
    for name, how in (("bird-batches", TESTED_BATCHES), ("hdsmc-3", "tested")):
        backend = make(gap.particles)
        f = Flow(backend, gap, name, seed=81, how=how)
        backend.warm_the_turning(0.0)
        start = turning_of(backend.sums())
        steps = int(math.ceil(time / gap.time_step))
        half = None
        for step in range(1, steps + 1):
            f.step()
            if half is None and step % 20 == 0:
                now = turning_of(backend.sums())
                if now["turning"] > 0.3 * start["flight"]:
                    half = step * gap.time_step
        end = turning_of(backend.sums())
        del backend
        found.append((name, start, end, half))
    scatter = math.sqrt(5.0 / (3.0 * gap.particles))
    ok = True
    said = []
    for name, start, end, half in found:
        level = 0.6 * start["flight"]
        ok = ok and abs(end["energy"] / start["energy"] - 1.0) < 1e-10 and half is not None
        ok = ok and abs(end["flight"] - end["turning"]) < (4.0 * scatter + 0.002) * level
        said.append(
            "%s: the flight ends at %.4f and the turning at %.4f, against %.4f for three fifths of the flight at the start (%+.1f scatters between the two), with the turning half way there at the time %.2f"
            % (name, end["flight"], end["turning"], level, (end["flight"] - end["turning"]) / (scatter * level), half or -1.0)
        )
    report.check(ok, "%s, %d molecules whose turning starts at nothing, to the time %.0f; %s" % (gas.name, gap.particles, time, "; ".join(said)))


def check_the_wave(make, report, gas, particles, name="hdsmc-3-8", mach=4.0, zeta=3.2):
    """A shock wave in a gas of rods: its two ends by the laws, with the
    heats in the ratio 7 to 5, and the turning as hot as the flight behind
    it."""
    gap = shock.stream_onto_a_mirror(mach, 1, 100, zeta, gas, travel=40.0, fastest=6.0)
    per_cell = max(20, particles // gap.layers)
    gap = shock.stream_onto_a_mirror(mach, 1, per_cell, zeta, gas, travel=40.0, fastest=6.0)
    f = Flow(make(gap.particles), gap, name, how="tested")
    measured, _ = shock.run_the_wave(f)
    profile = measured.profile()
    wave = gap.wave
    behind = [row for row in profile if 5.0 < row[0] < 15.0]
    mean = lambda k: sum(row[k] for row in behind) / len(behind)
    density, warm, turning = mean(1) / wave.density, mean(3) / wave.temperature, mean(11) / wave.temperature
    middle = [row for row in profile if abs(row[0]) < 8.0]
    quarter = len(middle) // 4
    worst = max(
        abs(sum(row[k] for row in middle[q * quarter : (q + 1) * quarter]) / quarter - 1.0) for q in range(4) for k in (8, 9, 10)
    )
    unit = per_cell / gap.width
    allowed = 5.0 * math.sqrt(gap.way * wave.density * unit) / ((wave.density - 1.0) * unit) / (0.45 * gap.way) + 0.002
    speed = measured.speed() / wave.out
    of_atoms = shock.Wave(mach)
    report.check(
        abs(speed - 1.0) < allowed and abs(density - 1.0) < 0.01 + allowed and abs(warm - 1.0) < 0.01 + allowed
        and abs(turning - 1.0) < 0.01 + allowed and worst < 0.01 + 2.0 * allowed,
        "%s, Mach %.0f in %s, %.0e particles: the wave moves at %.4f of its speed, and the gas behind it has %.4f of the density, %.4f of the temperature in its flight and %.4f of it in its turning, of the laws for a gas of rods (for atoms the density would be %.3f times as high and the temperature %.3f); what goes through is the same from end to end to %.4f"
        % (
            name, mach, gap.gas.name, gap.particles, speed, density, warm, turning, of_atoms.density / wave.density,
            of_atoms.temperature / wave.temperature, worst,
        ),
    )


def check_the_laws(report):
    """The two ends of a wave for the ratio 7 to 5: what goes into it comes
    out of it."""
    worst = 0.0
    for mach in (1.2, 1.55, 3.0, 8.0, 15.0):
        wave = shock.Wave(mach, gases.HEAT_RATIO_OF_RODS)
        u, n, t = wave.out, wave.density, wave.temperature
        into = wave.fluxes()
        # A rod carries seven halves of its temperature with it.
        out = (n * u, n * (u * u + t), n * u * 0.5 * (u * u + 7.0 * t))
        worst = max(worst, max(abs(a / b - 1.0) for a, b in zip(out, into)))
    weak = shock.Wave(1.0 + 1e-9, gases.HEAT_RATIO_OF_RODS)
    report.check(
        worst < 1e-13 and abs(weak.density - 1.0) < 1e-8,
        "the two ends of a shock wave in a gas of rods: the particles, the momentum and the energy that go in come out, to %.0e, at Mach 1.2 to 15; a wave of no strength changes nothing" % worst,
    )


# ---------------------------------------------------------------- all of it


def gases_to_check(report, kelvin=300.0):
    """The made-up rotor, and nitrogen and carbon dioxide where their
    constants are in."""
    out = [gases.made_up_rotors(kelvin)]
    for name, make in (("nitrogen", gases.nitrogen), ("carbon dioxide", gases.carbon_dioxide)):
        try:
            out.append(make(kelvin))
        except molecule_force.NotInYet as why:
            _note(report, "%s: %s; none of its checks is made, and none of its runs can be" % (name, why))
    return out


def all_molecule_checks(make, particles, say=print, long=False, particles_of_the_long=None):
    report = Report(say)
    check_the_damping(make, report)
    check_the_laws(report)
    for gas in gases_to_check(report):
        if not gas.molecule.made_up:
            check_the_printed_energies(report, gas.molecule)
            check_the_printed_well(report, gas.molecule)
        check_the_force(make, report, gas)
        for kelvin in (300.0, 6000.0):
            check_the_paths(make, report, _with(gas) if kelvin == gas.kelvin else gases.MoleculesFollowed(
                gas.molecule, kelvin, reach=gas.reach, stride=gas.stride, fades_from=gas.fades_from / gas.reach, diameter=gas.diameter))
        check_the_collisions(make, report, gas, particles)
        check_the_start(make, report, gas, particles)
        check_the_walls(make, report, gas, particles)
        check_what_is_kept(make, report, gas, max(4000, particles // 8))
        by = ("packed", "tested", "unwaited 0.1", "unwaited 1.2", "cells")
        small = max(1, particles // 160000)
        # The gas that these are held against is made with one thread to a
        # cell, which follows the paths of its cell one after another. On a
        # card one thread is slow, so the large cells are of 1000 and of
        # 300 molecules here, where those of argon are of 3000: with 3000
        # and the long step this took the card twelve minutes for a gas.
        check_the_same_gas(
            make, report,
            [flow.gas_at_rest(60 * small, 20, 40, 0.3, (DIFFUSE, 0.3, 1.2), (DIFFUSE, -0.3, 0.8), gas=gas),
             flow.gas_at_rest(3 * small, 20, 1000, 0.3, (DIFFUSE, 0.3, 1.2), (DIFFUSE, -0.3, 0.8), gas=gas)],
            ways=WAYS_OF_THE_BATCHES + (TESTED_BATCHES,), by=by, names=("hdsmc-2", "hdsmc-3"),
        )
        check_the_same_gas(
            make, report,
            [flow.gas_at_rest(60 * small, 20, 40, 2.4, (DIFFUSE, 0.3, 1.2), (DIFFUSE, -0.3, 0.8), gas=gas),
             flow.gas_at_rest(10 * small, 20, 300, 2.4, (DIFFUSE, 0.3, 1.2), (DIFFUSE, -0.3, 0.8), gas=gas)],
            ways=(TESTED_BATCHES,), by=by, names=("hdsmc-2-5", "hdsmc-3-6"),
        )
        check_the_carried(make, report, gap=flow.sheared_gas(max(1, particles // 150000), 3000, 2.4, gas=gas))
        if long:
            check_the_cold_turning(make, report, gas, particles_of_the_long or particles)
            check_the_wave(make, report, gas, particles_of_the_long or particles)
    return report


if __name__ == "__main__":
    from flow_backends import FlowCpu

    count = int(float(sys.argv[1])) if len(sys.argv) > 1 else 20000
    result = all_molecule_checks(FlowCpu, count, long=len(sys.argv) > 2)
    print("%d checks, %d failed" % (len([l for l in result.lines if not l.startswith("note")]), result.failed))
    sys.exit(1 if result.failed else 0)
