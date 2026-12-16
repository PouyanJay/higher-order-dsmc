"""What a step made of rounds leaves of a gas, worked out group by group.

For Maxwell molecules whose direction after a collision is drawn evenly,
two moments of the velocity close on themselves, far from equilibrium
too. When a particle of a group collides with one of another, both leave
with the stress

    S = (S1 + S2) / 4

and, with D what the fourth moment of the speed is over 5/3 of the square
of the second (where it ends),

    D = (D1 + D2 - S1 : S2) / 3.

So the shares, the stress and D of the groups can be taken through the
rounds of any layout (gpu/layout.py), and give what the scheme leaves with
no noise. The Boltzmann equation itself gives dS/dt = -S/2 and
dD/dt = -(D + S : S) / 3, with the time in mean collision times.
"""

import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "gpu"))
from layout import Layout, Stages  # noqa: E402

PARTICLES = 10**9


def kinds_of(name, zeta):
    """The pairs of each round as (group, group, pairs over particles)."""
    layout = (Stages if name.startswith("stages") else Layout)(1 if name == "nanbu" else int(name.split("-")[1]), zeta, PARTICLES, 1)
    return [[(low, high, pairs / PARTICLES) for low, high, pairs in kinds] for kinds in layout.kinds]


def a_step(kinds, stress, fourth, square):
    """The stress, as a share of one whose square is `square`, and D after
    one step, from what they are before it."""
    groups = [(1.0, stress, fourth)] + [(0.0, 0.0, 0.0)] * len(kinds)
    for k, pairs in enumerate(kinds, 1):
        held = [share for share, _, _ in groups]
        into = [0.0, 0.0, 0.0]
        for low, high, p in pairs:
            (_, s1, d1), (_, s2, d2) = groups[low], groups[high]
            held[low] -= p
            held[high] -= p
            into[0] += 2 * p
            into[1] += 2 * p * 0.25 * (s1 + s2)
            into[2] += 2 * p * (d1 + d2 - s1 * s2 * square) / 3.0
        groups = [(share, s, d) for share, (_, s, d) in zip(held, groups)]
        groups[k] = (into[0], into[1] / into[0], into[2] / into[0]) if into[0] else (0.0, 0.0, 0.0)
    return sum(g[0] * g[1] for g in groups), sum(g[0] * g[2] for g in groups)


def left(name, zeta, steps, fourth, square):
    stress, kinds = 1.0, kinds_of(name, zeta)
    for _ in range(steps):
        stress, fourth = a_step(kinds, stress, fourth, square)
    return stress, fourth


def exact(time, fourth, square):
    """D of the Boltzmann equation; the stress is exp(-t / 2) of it."""
    fall = math.exp(-time / 3.0)
    return fourth * fall - 0.5 * square * (fall - math.exp(-time))


if __name__ == "__main__":
    for name in ("nanbu", "hdsmc-2", "stages-2", "hdsmc-3", "stages-3"):
        print(name, ["%.2e" % (left(name, 2.0 / n, n, 1.0, 1.0)[1] - exact(2.0, 1.0, 1.0)) for n in (4, 8, 16, 32, 64)])
