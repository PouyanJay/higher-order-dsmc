# higher-order-dsmc

A solver for the high-order direct simulation Monte Carlo method (H-DSMC) for rarefied gas flows, and the tests that show what the order of its collision step is worth.

**Status: four steps of eight are built.** The collision step of H-DSMC is in [crates/hdsmc](crates/hdsmc), in full for one gas in one cell: any order, Maxwell molecules, hard spheres and variable hard spheres, with its checks against the exact answers of Section 2.9 of the article, in cells of a hundred thousand particles and in cells of four. In small cells, and at the longest step of an order, the step does four things that the article does not describe; [build-plan.md](build-plan.md) says what they are and why (Section 3, and the first of the open decisions). A cell can be too small for its order. The step does not refuse it: it counts, the tally of a run adds the counts up, and a run that counted more than one in a thousand collisions is failed. The two schemes it is compared with, Bird's DSMC and Nanbu's scheme, are in [crates/baselines](crates/baselines), written apart from it and checked against the same exact answers. The first five of the fifteen tests, the ones of a single cell (Tests 1 to 4 and 14), are in [crates/tests](crates/tests), and run in a browser as they do on a laptop, to the last digit: [crates/browser](crates/browser) compiles them to a WebAssembly kernel, and [web](web) is the TypeScript that loads it, runs a test off the main thread, and hands a page the result. The domains and the other ten tests are yet to come. [build-plan.md](build-plan.md) says what will be built, in what order, and how it will be checked.

To run the checks, with [Rust](https://www.rust-lang.org/tools/install) installed:

```bash
cargo test
```

To run a test of the article and get its result as JSON (here Test 1, a beam into a gas at rest):

```bash
cargo run --release -p hdsmc-tests -- 1
```

To build the kernel for the browser and check it against the native build, with [Node](https://nodejs.org) installed (see [web/README.md](web/README.md)):

```bash
cd web && npm install && npm run build && npm test
```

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
