"""Algorithm 2 as it is printed, beside rounds that wait, on a small model.

Run from paper/:  uv run python second/carry_check.py

A pair collides with the probability (closing speed)/(bound), so whether it
collides depends on the velocities of its two particles. The length of its path
is drawn; a path that is not done within the budget is carried. Three ways are
compared, bit for bit, in 60 steps of 6 rounds with 60 particles:

  wait      every round is done before the next one begins
  at turn   Algorithm 2: every pair of the round takes its numbers, and whether
            it collides is decided when its turn has come
  early     the same, but whether a pair collides is decided when its round
            begins (the control: it reads velocities that a carried pair has
            not written yet, so it must differ where pairs are carried)

Every check stops with an error if it fails.
"""

import numpy as np

BOUND = 8.0
STEPS, PARTICLES, ROUNDS = 60, 60, 6


def check(name, ok, shown):
    print(("ok    " if ok else "FAILS ") + name + ": " + shown)
    if not ok:
        raise SystemExit("a check failed: " + name)


def make(seed):
    rng = np.random.default_rng(seed)
    start = rng.normal(size=(PARTICLES, 3))
    plan = []
    for _ in range(ROUNDS):
        order = rng.permutation(PARTICLES)
        pairs = order[: 2 * (PARTICLES // 3)].reshape(-1, 2)          # no particle is in two pairs of a round
        numbers = rng.random((len(pairs), 3))                         # the pair's own numbers: test, cosine, angle
        length = rng.geometric(1 / 377.0, size=len(pairs))            # the steps of its path
        plan.append((pairs, numbers, length))
    return start, plan


def passes(v, i, j, u):
    return u < np.linalg.norm(v[i] - v[j]) / BOUND


def collide(v, i, j, u):
    g = np.linalg.norm(v[i] - v[j])
    c = 2 * u[1] - 1
    s = np.sqrt(1 - c * c)
    a = 2 * np.pi * u[2]
    n = np.array([c, s * np.cos(a), s * np.sin(a)])
    m = 0.5 * (v[i] + v[j])
    v[i] = m + 0.5 * g * n
    v[j] = m - 0.5 * g * n


def rounds_that_wait(start, plan):
    v = start.copy()
    for pairs, numbers, _ in plan:
        for (i, j), u in zip(pairs, numbers):
            if passes(v, i, j, u[0]):
                collide(v, i, j, u)
    return v


def rounds_that_do_not_wait(start, plan, budget, at_turn):
    v = start.copy()
    asked = np.zeros(PARTICLES, int)
    served = np.zeros(PARTICLES, int)
    W = []
    held = 0

    def second_loop():
        nonlocal W
        ready = [p for p in W if served[p["i"]] == p["ti"] and served[p["j"]] == p["tj"]]
        done = []
        for p in ready:                                               # all of them at once: no two hold one particle
            if not p["tested"]:
                p["tested"] = True
                p["collides"] = passes(v, p["i"], p["j"], p["u"][0])
            if p["collides"]:
                p["left"] -= budget
                if p["left"] > 0:
                    continue
                collide(v, p["i"], p["j"], p["u"])
            done.append(p)
        for p in done:
            served[p["i"]] += 1
            served[p["j"]] += 1
        W = [p for p in W if not any(p is q for q in done)]

    for pairs, numbers, length in plan:
        for (i, j), u, steps in zip(pairs, numbers, length):
            held += asked[i] != served[i] or asked[j] != served[j]
            p = dict(i=i, j=j, u=u, left=int(steps), ti=asked[i], tj=asked[j], tested=False, collides=False)
            if not at_turn:                                           # the control: decided when the round begins
                p["tested"] = True
                p["collides"] = passes(v, i, j, u[0])
            W.append(p)
            asked[i] += 1
            asked[j] += 1
        second_loop()
    passes_made = 0
    while W:
        second_loop()
        passes_made += 1
        if passes_made > 10**6:
            raise SystemExit("the rounds do not come to an end")
    return v, held


for budget in (10**9, 500, 50):
    same = early = held = 0
    for seed in range(STEPS):
        start, plan = make(seed)
        wanted = rounds_that_wait(start, plan)
        a, h = rounds_that_do_not_wait(start, plan, budget, at_turn=True)
        b, _ = rounds_that_do_not_wait(start, plan, budget, at_turn=False)
        same += np.array_equal(a, wanted)
        early += np.array_equal(b, wanted)
        held += h
    check("budget %d: the same gas as rounds that wait, bit for bit" % budget, same == STEPS,
          "%d of %d steps; pairs that held a particle of an unfinished pair: %d" % (same, STEPS, held))
    if held:
        check("control: decided when the round begins, the gas differs", early < STEPS, "the same in only %d of %d steps" % (early, STEPS))
    else:
        check("with no pair carried the early test is the same too", early == STEPS, "%d of %d steps" % (early, STEPS))

print("all checks passed")
