# Rounds of independent pairs, to higher orders

The programs behind Section 12 of the second version of the paper (its nearest relatives) and behind Proposition A.14 of its Appendix A (the fewest rounds). They ask two questions. Can a scheme made of rounds of independent pairs reach the order m in fewer than m rounds? And how far do the rounds of Runge and Kutta with weights that are not negative (Nanbu's steps mixed in the form of Shu and Osher) go, beside H-DSMC of the same order?

Run them from this folder, with the environment of `paper/` (`uv run python <program> ...`). Each writes its files into the folder it runs from.

## The programs

| Program | What it does |
|---|---|
| `trees.py` | Rooted trees and the order conditions of a Runge-Kutta method, for any right hand side and for a quadratic one (no vertex with more than two children) |
| `search.py` | Looks for a method of `s` stages and order `p` whose step is a mean of Euler steps with weights that are not negative up to the step `r`: `python search.py s p most r starts [seed]`. Writes `found-s-p-most.npy` |
| `rounds_search.py` | The same with several stages in one round, so that a method costs its longest chain of stages: `python rounds_search.py p most r starts seed n1 n2 ...`. Writes `rounds-p-most-n1_n2_....npy`, or `near-...` when it comes close and stops |
| `polish.py` | A second pass on a near miss of `rounds_search.py`, with the weights that are nearly zero held at zero |
| `more.py` | Harder looks at the cases that decide the question, with and without the condition on the signs |
| `verify.py`, `verify_rounds.py` | Checks that do not use the trees: each method found is run on `f' = B(f, f) - f` with 12 states and a random collision table, and its order is read from how the error falls as the step is halved |
| `barrier.py` | Why the rounds with weights that are not negative stop at the order 6 for a quadratic equation: the parts of the argument that a program can check |
| `histories.py` | Every scheme of the kind as shares of collision histories, against the exact shares of Wild's sum |
| `hdsmc_orders.py` | H-DSMC at the orders 2 to 8 on the same test equation, in exact fractions |
| `compare_errors.py` | H-DSMC beside the rounds of Runge and Kutta of the same order, 2 to 6 |
| `gas.py` | The schemes of `histories.py` in a gas of Maxwell molecules, by the two moments that close on themselves |
| `rounds.py` | Rounds against accuracy in a gas at rest, as in Section 10 of the paper |
| `floor_check.py` | Checks for the statement that the order m takes at least m rounds (Proposition A.14) |

## What they left

- `found-*.npy` and `rounds-*.npy`: the methods found. The first number of each file is the step `r` up to which its weights are not negative, the rest are its coefficients.
- `batch.log`, `five.log`, `six.log`, `second.log`: what the searches printed, one line a shape (its order, its rounds, its conditions and free numbers, how many starts, and the least residual). `jobs.txt` is the list of shapes of the last batch.

## The readings

The four folders `review`, `review-floor`, `review-floor-2` and `review-floor-3` hold the programs of the in-project readings of the two claims, each made apart from the drafting and told to break the claim: `review` for the barrier at the order 7, the three others for the fewest rounds, in the order in which they were made. They are not an outside review. What each reading found, and what was changed after it, is in `paper/plan.md`, Section 2.
