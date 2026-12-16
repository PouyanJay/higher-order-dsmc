"""The step of H-DSMC laid out ahead of its collisions, and what it is to give.

The numbers are those of the solver: the shares of the groups, Eq. (22) of
the article, and the collisions of each round, Eq. (29). What is new here is
how the pairs of a round are picked, so that a graphics processor can make
them all at once with nothing to sort and nothing to lock.

The particles of a cell are put in a random order, every order as likely,
by a function of the place (kernels.h). A step is then written as runs of
places of that order: the pair `j` of a run is the places `from_a + j` and
`from_b + j`. Which particles a round takes is settled by the places alone,
before any collision, since a particle joins the group of its round whether
or not its collision changes it. As the order is random, every pair of a
round is as likely as any other.

Particles that have met in a step are kept apart for the rest of it, as in
the solver. Here that is by the layout and not by looking: the particles
that have met, a family, are kept together. A round takes whole families
out of a group and pairs the members of one with those of another, so two
of a family are never paired. A group is a list of bundles; a bundle is
some runs of one length, and the places at one offset of its runs are one
family or more. The last round of a step may take part of a family, since
nothing comes after it.

So that every round takes whole families, the collisions of a round are
made in whole numbers of families: twos in the second round, up to
sixteens in the fifth. What a round is owed is carried to the next step, so
that over the steps it makes what Eq. (29) asks. The solver draws for each
collision which two groups it takes from; here each such kind of pair is
given its share of the round, which leaves the same gas on average. From
the fourth order on a group holds particles made by different kinds of
pair, and a round takes of each as the group holds of it.
"""

import math
import random


def series_of_the_shares(order):
    """The shares of the groups as polynomials of the collision fraction:
    the share of the group `j` is `zeta ** j` times the polynomial whose
    coefficients, from the lowest power up, are the row `j`."""
    coefficients = [[] for _ in range(order + 1)]
    row = [0.0] * (order + 1)
    row[0] = 1.0
    coefficients[0].append(1.0)
    for k in range(1, order + 1):
        for j in range(k, -1, -1):
            from_below = j * row[j - 1] if j > 0 else 0.0
            row[j] = (from_below - (j + 1) * row[j]) / k
            coefficients[j].append(row[j])
    return coefficients


def shares_of_the_groups(order, zeta):
    """The share of the particles that end a step in each group, Eq. (22)."""
    coefficients = series_of_the_shares(order)
    shares = []
    power = 1.0
    for of_the_group in coefficients:
        polynomial = 0.0
        for c in reversed(of_the_group):
            polynomial = polynomial * zeta + c
        shares.append(power * polynomial)
        power *= zeta
    return shares


def collisions_per_round(particles, shares):
    """The collisions of each round, Eq. (29), as real numbers."""
    counts = [0.0] * (len(shares) - 1)
    taken_by_higher_rounds = 0.0
    for k in range(len(counts), 0, -1):
        counts[k - 1] = 0.5 * (particles * max(shares[k], 0.0) + taken_by_higher_rounds)
        taken_by_higher_rounds += 2.0 / k * counts[k - 1]
    return counts


def held_by_group(j, rate):
    """What a particle of the group `j` holds of a quantity that relaxes
    `rate` times as fast as the particles collide."""
    product = 1.0
    for i in range(1, j + 1):
        product *= (i - rate) / i
    return product


def left_by_a_step(order, zeta, rate):
    """What one step of the order `order` leaves of such a quantity."""
    return sum(a * held_by_group(j, rate) for j, a in enumerate(shares_of_the_groups(order, zeta)))


# The rates, against that of the collisions, at which Maxwell molecules
# lose the stress and the heat flux.
RATES = (0.5, 1.0 / 3.0)


class Bundle:
    """Some runs of places of one length; the places at one offset of the
    runs are one family, or several. `held` is what a particle of the
    bundle holds, on average, of the stress and of the heat flux that it
    began the step with: two particles that collide are each left with the
    mean of what the two held, less what a collision loses."""

    __slots__ = ("starts", "length", "held")

    def __init__(self, starts, length, held):
        self.starts = starts
        self.length = length
        self.held = held


def _after(held_a, held_b):
    return tuple((1.0 - rate) * 0.5 * (a + b) for rate, a, b in zip(RATES, held_a, held_b))


def _largest_family(group):
    return max((len(bundle.starts) for bundle in group), default=1)


def _available(group, family):
    return sum(bundle.length // (family // len(bundle.starts)) for bundle in group)


def _split(wanted, held):
    """Shares `wanted` out among stores that hold `held`, to each as it
    holds, in whole numbers that add up to `wanted`."""
    total = sum(held)
    assert wanted <= total, "a group was asked for more than it holds"
    if total == 0:
        return [0] * len(held)
    taken = [wanted * h // total for h in held]
    by_what_is_left_over = sorted(range(len(held)), key=lambda i: -(wanted * held[i] % total))
    for i in by_what_is_left_over[: wanted - sum(taken)]:
        taken[i] += 1
    return taken


def _take(group, family, wanted):
    """Takes `wanted` offsets of `family` runs each out of a group, from
    each of its bundles as the bundle holds. The bundles of a group were
    made by different kinds of pair, and a particle of the group is to be
    as likely to go on whichever made it: taking off the front of the
    group would send on the particles of one kind before the others."""
    folds = [family // len(bundle.starts) for bundle in group]
    taken = _split(wanted, [bundle.length // fold for bundle, fold in zip(group, folds)])
    pieces = []
    for bundle, fold, length in zip(group, folds, taken):
        if length == 0:
            continue
        pieces.append(([s + c * length for c in range(fold) for s in bundle.starts], length, bundle.held))
        used = fold * length
        bundle.starts = [s + used for s in bundle.starts]
        bundle.length -= used
    group[:] = [bundle for bundle in group if bundle.length > 0]
    return pieces


def _matched(first, second):
    """Cuts two lists of pieces of the same total length to the same
    lengths, piece by piece."""
    first = list(first)
    second = list(second)
    out = []
    i = j = 0
    while i < len(first) and j < len(second):
        (a, la, ha), (b, lb, hb) = first[i], second[j]
        length = min(la, lb)
        out.append((a, b, length, ha, hb))
        if la == length:
            i += 1
        else:
            first[i] = ([s + length for s in a], la - length, ha)
        if lb == length:
            j += 1
        else:
            second[j] = ([s + length for s in b], lb - length, hb)
    return out


class Layout:
    """The steps of H-DSMC of one order in a cell of `particles` particles,
    at the collision fraction `zeta`. Order 1 is Nanbu's scheme."""

    def __init__(self, order, zeta, particles, seed):
        shares = shares_of_the_groups(order, zeta)
        lowest = min(shares)
        if lowest < -1e-12:
            raise ValueError(
                "the share of a group is %g, which is negative: the step is too long for the order %d"
                % (lowest, order)
            )
        targets = collisions_per_round(particles, shares)
        # The kinds of pair of each round, as (the lower group, the higher
        # group, the pairs): the round k takes a particle of the group j
        # with one of the group k - 1 - j.
        kinds = [
            [(low, k - 1 - low, (1.0 if low == k - 1 - low else 2.0) / k * targets[k - 1]) for low in range((k - 1) // 2 + 1)]
            for k in range(1, order + 1)
        ]
        self._set_up(order, zeta, particles, seed, shares, kinds)

    def _set_up(self, order, zeta, particles, seed, shares, kinds):
        self.order = order
        self.zeta = zeta
        self.particles = particles
        self.shares = shares
        self.kinds = kinds
        # Whether two kinds of pair of the last round take from one group,
        # so that what the first takes is to be out of the way of the second.
        self.shared_at_the_last = len({g for low, high, _ in kinds[-1] for g in {low, high}}) < sum(
            len({low, high}) for low, high, _ in kinds[-1]
        )
        self._owed = {}
        self._random = random.Random(seed)
        self.leaves_of_no_step = (1.0,) * len(RATES)
        self.leaves = self.leaves_of_no_step

    def step(self):
        """The rounds of one step: for each, its runs as
        `(from_a, from_b, length, group_a, group_b)`. `self.leaves` is then
        what the step leaves of the stress and of the heat flux of a gas
        whose particles are independent, as these very rounds leave it."""
        groups = [[Bundle([0], self.particles, (1.0,) * len(RATES))]] + [[] for _ in range(self.order)]
        rounds = []
        lost = [0.0] * len(RATES)

        def lose(pairs, held_a, held_b):
            for r, rate in enumerate(RATES):
                lost[r] += rate * pairs * (held_a[r] + held_b[r])

        for k in range(1, self.order + 1):
            last = k == self.order
            runs = []
            for low, high, target in self.kinds[k - 1]:
                same = low == high
                family = max(_largest_family(groups[low]), _largest_family(groups[high]))
                key = (k, low, high)
                if key not in self._owed:
                    # A cell begins owed a random part of what it makes at a
                    # time, so that its first step is right on average too.
                    self._owed[key] = self._random.random() * (1 if last else family)
                self._owed[key] += target
                wanted = int(math.floor(self._owed[key]))

                made = 0
                if last and not same and not self.shared_at_the_last:
                    # Nothing comes after the last round, and no family is
                    # in two groups, so any place of the one group goes
                    # with any place of the other. Each run of a group
                    # gives as it holds.
                    first = [(s, b.length, b.held) for b in groups[low] for s in b.starts]
                    second = [(s, b.length, b.held) for b in groups[high] for s in b.starts]
                    count = min(wanted, sum(p[1] for p in first), sum(p[1] for p in second))
                    first = [
                        (p[0], t, p[2]) for p, t in zip(first, _split(count, [p[1] for p in first])) if t
                    ]
                    second = [
                        (p[0], t, p[2]) for p, t in zip(second, _split(count, [p[1] for p in second])) if t
                    ]
                    i = j = 0
                    while made < count:
                        (a, la, ha), (b, lb, hb) = first[i], second[j]
                        length = min(la, lb, count - made)
                        runs.append((a, b, length, low, high))
                        lose(length, ha, hb)
                        made += length
                        first[i] = (a + length, la - length, ha)
                        second[j] = (b + length, lb - length, hb)
                        if first[i][1] == 0:
                            i += 1
                        if second[j][1] == 0:
                            j += 1
                else:
                    held = _available(groups[low], family)
                    if same:
                        held //= 2
                    else:
                        held = min(held, _available(groups[high], family))
                    offsets = min(wanted // family, held)
                    first = _take(groups[low], family, offsets)
                    second = _take(groups[high], family, offsets)
                    for a, b, length, ha, hb in _matched(first, second):
                        runs.extend((a[i], b[i], length, low, high) for i in range(family))
                        groups[k].append(Bundle(a + b, length, _after(ha, hb)))
                        lose(family * length, ha, hb)
                        made += family * length
                    # The last round may take part of a family.
                    rest = wanted - made
                    if last and 0 < rest < family and held > offsets:
                        (a, _, ha), = _take(groups[low], family, 1)
                        (b, _, hb), = _take(groups[high], family, 1)
                        runs.extend((a[i], b[i], 1, low, high) for i in range(rest))
                        lose(rest, ha, hb)
                        made += rest
                self._owed[key] -= made
            rounds.append(runs)
        self.leaves = tuple(1.0 - x / self.particles for x in lost)
        return rounds


class Stages(Layout):
    """The orders 2 and 3 made of plain steps of Nanbu's scheme on parts of
    the gas: the scheme that a reader who knows the methods of Runge and
    Kutta would try first, to be held against H-DSMC.

    A step of Nanbu's scheme is a step of Euler's method, and a method of
    Runge and Kutta whose stages are means of such steps can be made of
    particles, a mean being a part of the gas that takes the step and a
    part that does not. For the order 2, Heun's method, half of the gas is
    set aside, and the other half makes two steps one after the other. For
    the order 3, that of Shu and Osher, a third is set aside; of the rest a
    quarter makes two steps; and then all of the rest makes one. A part
    takes a step as long as that of the whole, so the longest is 1, where
    H-DSMC of the order m stops at 2 / (m + 1).

    It is as many rounds as the order, with as many pairs in all as H-DSMC
    makes, and it is laid out as H-DSMC is, so that the two cost the same
    but for how many pairs each round has. The group of a particle is here
    the last round that it was in, and the pairs of a round are drawn from
    all of its part, so they are of every kind that its part holds. Two
    that have met are kept apart, as in H-DSMC."""

    def __init__(self, order, zeta, particles, seed):
        if order not in (2, 3):
            raise ValueError("stages are laid out for the orders 2 and 3")
        if zeta > 1.0 + 1e-12:
            raise ValueError("a step of %g is too long for the steps of Nanbu's scheme that it is made of" % zeta)
        n = float(particles)

        def drawn_from(shares, pairs):
            """`pairs` pairs out of a part whose groups have the shares."""
            return [
                (low, high, (1.0 if low == high else 2.0) * shares[low] * shares[high] * pairs)
                for low in range(len(shares)) for high in range(low, len(shares))
            ]

        if order == 2:
            kinds = [[(0, 0, 0.25 * zeta * n)], drawn_from((1.0 - zeta, zeta), 0.25 * zeta * n)]
            shares = [0.0, 0.5 * zeta * (1.0 - zeta), 0.5 * zeta]
        else:
            twice = (0.25 * zeta * (1.0 - zeta), 0.25 * zeta)
            part = (1.0 - sum(twice),) + twice
            kinds = [
                [(0, 0, zeta * n / 12.0)], drawn_from((1.0 - zeta, zeta), zeta * n / 12.0),
                drawn_from(part, zeta * n / 3.0),
            ]
            left = 2.0 / 3.0 * (1.0 - zeta)
            shares = [0.0, left * twice[0], left * twice[1], 2.0 / 3.0 * zeta]
        shares[0] = 1.0 - sum(shares)
        self._set_up(order, zeta, particles, seed, shares, kinds)


def looked_through(rounds, particles):
    """Goes through the rounds of a step place by place, as a check on the
    layout: how many pairs hold two places that had met before their round,
    how many places were not of the group that their run said, how many
    places each group is left with, and what the places are left holding
    of the stress and of the heat flux (see `Bundle`).

    The pairs of a round are made at once, from the particles as the rounds
    before left them. So what counts is whether two particles had met, or
    met a third, and so on, before the round began: two that had not are
    independent of one another when they collide, whatever else the round
    pairs."""
    parent = list(range(particles))
    group = [0] * particles
    held = [[1.0] * particles for _ in RATES]

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    kin = wrong = 0
    for k, runs in enumerate(rounds, start=1):
        met = []
        for from_a, from_b, length, group_a, group_b in runs:
            for j in range(length):
                a, b = from_a + j, from_b + j
                if group[a] != group_a or group[b] != group_b or a == b:
                    wrong += 1
                if root(a) == root(b):
                    kin += 1
                met.append((a, b))
                group[a] = group[b] = k
                for r, rate in enumerate(RATES):
                    held[r][a] = held[r][b] = (1.0 - rate) * 0.5 * (held[r][a] + held[r][b])
        for a, b in met:
            ra, rb = root(a), root(b)
            if ra != rb:
                parent[ra] = rb
    left = [0] * (len(rounds) + 1)
    for g in group:
        left[g] += 1
    leaves = tuple(sum(of_a_rate) / particles for of_a_rate in held)
    return {"kin": kin, "wrong": wrong, "left": left, "leaves": leaves}


class Owed:
    """A count that is not whole, made whole step by step with what is left
    over carried on, so that over the steps it is right."""

    def __init__(self, each_step, seed):
        self.each_step = each_step
        self._owed = random.Random(seed).random()

    def step(self):
        self._owed += self.each_step
        whole = int(math.floor(self._owed))
        self._owed -= whole
        return whole
