"""What is measured of two gases, argon and helium (gases.py).

The rows of the sums of a flow of two kinds hold, for each place of the
flow, the argon and then the helium (flow_kernels.h).
"""

import math

from flow import coefficient_by_the_step, left_of, slope


def of_each_kind(sums, moment):
    """One sum over the whole gas, for the argon and for the helium."""
    return sum(row[moment] for row in sums[0::2]), sum(row[moment] for row in sums[1::2])


def drift_between(sums):
    """The velocity along x of the argon less that of the helium."""
    (n1, n2), (v1, v2) = of_each_kind(sums, 0), of_each_kind(sums, 1)
    return v1 / n1 - v2 / n2


def temperatures_of_the_kinds(sums, masses):
    """The temperature of each kind about its own velocity."""
    out = []
    for kind in (0, 1):
        rows = sums[kind::2]
        n = sum(row[0] for row in rows)
        mean = [sum(row[m] for row in rows) / n for m in (1, 2, 3)]
        square = sum(row[4] + row[5] for row in rows) / n
        out.append(masses[kind] * (square - sum(v * v for v in mean)) / 3.0)
    return out


def momentum_and_energy(sums, masses):
    """Of the whole gas, for each particle."""
    n = sum(row[0] for row in sums)
    momentum = [sum(masses[i % 2] * row[m] for i, row in enumerate(sums)) / n for m in (1, 2, 3)]
    energy = sum(masses[i % 2] * (row[4] + row[5]) for i, row in enumerate(sums)) / n
    return momentum, energy


class Drift:
    """The rate at which the drift between two gases dies, over the exact
    rate, as the solver takes it (test_7.rs): the logarithm of what is
    left of the drift is fitted with a straight line against the time, as
    long as a fifth of the drift is to be left."""

    def __init__(self, gap, at_the_start):
        self.gap = gap
        self.rate = gap.gas.rate_of_the_drift(gap.of_the_first)
        self.start = at_the_start
        self.times = [0.0]
        self.logs = [0.0]

    def look(self, step, drift):
        time = step * self.gap.time_step
        left = drift / self.start
        if math.exp(-self.rate * time) >= 0.2 and left > 0.0:
            self.times.append(time)
            self.logs.append(math.log(left))

    def over_the_exact(self):
        return -slope(self.times, self.logs) / self.rate


def rate_of_the_drift_by_the_step(name, gap):
    """What a contestant is to give for the rate of the drift, over the
    exact rate: with x the step times the rate and r what a step leaves,
    -ln(r) / x."""
    x = gap.gas.rate_of_the_drift(gap.of_the_first) * gap.time_step
    return -math.log(left_of(name, gap.time_step, x / gap.time_step)) / x


# ----------------------------------------------------- two gases that mix


def first_mode(sums):
    """Half the mean over the argon of the cosine of pi times the place
    of an atom, counted in atoms, less that over the helium: 2 / pi when
    the gases are apart, and nothing when they are mixed."""
    (n1, n2), (c1, c2) = of_each_kind(sums, 0), of_each_kind(sums, 9)
    return 0.5 * (c1 / n1 - c2 / n2)


def time_of_the_first_mode(gap):
    """The time in which the first mode falls by e, by the equation of
    diffusion with the coefficient of the gas."""
    return gap.length**2 / (math.pi**2 * gap.gas.diffusion)


class Mixing:
    """The coefficient of diffusion from the first mode of two gases that
    mix, over that of the theory, as the solver takes it (test_13.rs): the
    logarithm of the mode is fitted against the time from a fifth of the
    run on."""

    def __init__(self, gap, time):
        self.gap = gap
        self.time = time
        self.times = []
        self.modes = []

    def look(self, time, mode):
        self.times.append(time)
        self.modes.append(mode)

    def over_the_theory(self):
        kept = [(t, m) for t, m in zip(self.times, self.modes) if t >= 0.2 * self.time and m > 0.0]
        rate = -slope([t for t, _ in kept], [math.log(m) for _, m in kept])
        return rate * time_of_the_first_mode(self.gap)


def diffusion_by_the_step(name, gap, time, looks, cells=200):
    """What a contestant is to give for the coefficient of diffusion,
    over that of the theory. At a step the coefficient of the method
    depends on the share of argon, since the drift dies at a rate that
    does; so the equation of diffusion is solved for the share of argon
    with that coefficient, over places counted in atoms, and its first
    mode fitted as that of the run is (test_13.rs)."""
    gas = gap.gas

    def coefficient(share):
        rate = gas.rate_of_the_drift(share)
        return coefficient_by_the_step(name, gap.time_step, rate)

    width = 1.0 / cells
    share = [1.0 if (c + 0.5) * width < 0.5 else 0.0 for c in range(cells)]
    most = max(coefficient(0.0), coefficient(0.5), coefficient(1.0))
    # Time in units of the length squared over the coefficient of the gas.
    step = 0.2 * width * width / most
    mixing = Mixing(gap, time)
    scale = gas.diffusion / gap.length**2
    now = 0.0
    for look in range(looks + 1):
        until = look * time / looks * scale
        while now < until:
            dt = min(step, until - now)
            flux = [
                coefficient(0.5 * (share[c] + share[c + 1])) * (share[c + 1] - share[c]) / width
                for c in range(cells - 1)
            ]
            for c in range(cells):
                share[c] += dt / width * ((flux[c] if c < cells - 1 else 0.0) - (flux[c - 1] if c else 0.0))
            now += dt
        # The mode of the share of argon: over the argon less over the
        # helium, each of half the atoms.
        over_argon = sum(s * math.cos(math.pi * (c + 0.5) * width) for c, s in enumerate(share)) / sum(share)
        over_helium = sum((1.0 - s) * math.cos(math.pi * (c + 0.5) * width) for c, s in enumerate(share)) / sum(1.0 - s for s in share)
        mixing.look(look * time / looks, 0.5 * (over_argon - over_helium))
    return mixing.over_the_theory()
