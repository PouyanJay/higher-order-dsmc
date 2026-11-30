# higher-order-dsmc

A solver for the high-order direct simulation Monte Carlo method (H-DSMC) for rarefied gas flows, and the tests that show what the order of its collision step is worth.

**Status: planning. Nothing is built yet.** [build-plan.md](build-plan.md) says what will be built, in what order, and how it will be checked.

## The method and the tests

Both are set out in full in the article:

**[A high-order Monte Carlo algorithm for the direct simulation of Boltzmann equation](https://pouyan.ai/publications/high-order-dsmc)**

Section 2 of the article derives the method. Section 3 sets out fifteen tests, from a single collision step with an exact answer to vortices between two cylinders. This repository will hold the code that runs those tests, and the results that the article shows.

## In short

The classic schemes let the time step of the collisions set their accuracy. H-DSMC carries the series in the time step further: within one step a particle may carry the outcome of two, three or more collisions, each kind with its own probability, and a method of order $m$ follows the collision equation to the $m$th order in the step, at the same number of collisions as the classic schemes.

The solver will run five methods side by side on every test: an exact answer or a reference run, Bird's DSMC, Nanbu's scheme, and H-DSMC of the second and third order.

## Paper

P. Jahangiri, A. Nejat, J. Samadi, A. Aboutalebi, "A high-order Monte Carlo algorithm for the direct simulation of Boltzmann equation", Journal of Computational Physics 231 (2012) 4578-4596. [doi:10.1016/j.jcp.2012.02.029](https://doi.org/10.1016/j.jcp.2012.02.029)

The article above is adapted from this paper and is the specification for this code.
