# The paper

The journal paper on H-DSMC, in two versions. Every number in it is read from the result files of the repository (`../results`), and no number in a table is typed by hand.

**Version two**, the one being written: *Accurate collisions from independent pairs: high-order direct simulation Monte Carlo on GPUs*. It is `tex/main-2.tex`, with its sections in `tex/sections-2`, its tables in `tex/tables-2`, its figures in `figures-2` and its supplement in `tex/supplement-2.tex`. The figures are drawn by the programs of `second`, the tables by `second/tables.py` and `second/molecules.py`. The built paper is `tex/main-2.pdf`.

**Version one**, kept as it was on 15 December 2026: `tex/main.tex`, with `tex/sections`, `tex/tables`, `figures` and `tex/supplement.tex`, drawn by the programs `figure_*.py` and `tables.py` of this folder. It is not changed.

## The folders

| Folder or file | What it holds |
|---|---|
| `tex` | The LaTeX of both versions, the bibliography of each (`references.bib`, `references-2.bib`), the built papers, and the sum sign of version two (`symsum.*`, made by `second/sum_sign.py`) |
| `second` | The programs of version two: one for each figure, the tables, the look of the figures (`look.py`), the drawings of solids (`light.py` and `light.c`), the drawing at the head of the repository's readme (`idea_page.py`, which writes into `../docs`), and the checks of what the text derives (`knudsen_check.py`, `derivation_check.py`, `carry_check.py`, `longest_step_check.py`, `relaxed_conditions.py`) |
| `second/higher_rounds` | The search for schemes of rounds of independent pairs at higher orders, and the readings of its two claims (its own readme) |
| `figures`, `figures-2` | The figures of the two versions, as PDF and PNG |
| `data` | Every speed measured on a graphics processor, in one table (`speeds.csv`, `speeds.md`, written by `speeds.py`) |
| `literature` | Notes on the literature, each source marked with how much of it was read, and in `literature/data` the measured and published numbers that the flows are held against, each file with its source in its first lines |
| `reviews` | Reviews of the drafts, kept as they were written |
| `plan.md` | The plan of the paper: its story, what it may claim and what it may not, the sections, and a record of every change and every reading of it |
| `stored.py`, `shock_data.py`, `speeds.py` | The readers of the result files, shared by the figures and the tables |
| `moments.py`, `probabilities.py` | What a step made of rounds leaves of a gas, and the probabilities of a step for the orders 1 to 24, in whole numbers and fractions |

## Building it

`BUILD.md` says how the paper was built, with what, and what came out.
