# higher-order-dsmc

A solver for the high-order direct simulation Monte Carlo method (H-DSMC) for rarefied gas flows, and the tests that show what the order of its collision step is worth.

**Status: seven of the eight steps of the article's tests are built.** Three more steps come after them, on what the method is for ([build-plan.md](build-plan.md), Section 10). The collision step of H-DSMC is in [crates/hdsmc](crates/hdsmc), in full for one gas in one cell: any order, Maxwell molecules, hard spheres and variable hard spheres, with its checks against the exact answers of Section 2.9 of the article, in cells of a hundred thousand particles and in cells of four. In small cells, and at the longest step of an order, the step does four things that the article does not describe; [build-plan.md](build-plan.md) says what they are and why (Section 3, and the first of the open decisions). A cell can be too small for its order. The step does not refuse it: it counts, the tally of a run adds the counts up, and a run that counted more than one in a thousand collisions is failed. The two schemes it is compared with, Bird's DSMC and Nanbu's scheme, are in [crates/baselines](crates/baselines), written apart from it and checked against the same exact answers. Fourteen of the fifteen tests are in [crates/tests](crates/tests). The six of a single cell (Tests 1 to 4, 7 and 14) and the beam through a slab of gas (Test 8) run in a browser as they do on a laptop, to the last digit: [crates/browser](crates/browser) compiles them to a WebAssembly kernel, and [web](web) is the TypeScript that loads it, runs a test off the main thread, and hands a page the result. The gas between two planes, with its walls and both ways of taking flight and collisions in turn, is in the solver ([crates/hdsmc/src/planes.rs](crates/hdsmc/src/planes.rs)), and on it stand the viscosity, the heat conduction and the wall set in motion (Tests 5, 6 and 10), which take minutes and are run ahead of time: their results are in [results](results). The gas between two cylinders, followed along the radius alone or along the radius and the axis, is in the solver too ([crates/hdsmc/src/cylinders.rs](crates/hdsmc/src/cylinders.rs)), and on it stand the torque between two cylinders and the vortices that form between them when the inner one turns fast enough (Tests 9 and 11), which take hours. The step is carried over to a mixture of gases too ([crates/hdsmc/src/mixture.rs](crates/hdsmc/src/mixture.rs); the derivation is in [build-plan.md](build-plan.md), Section 3, and is yet to be added to the article): every gas of a cell is given one rate of collision, after which the mixture is one gas of particles that carry the name of their gas, and the probabilities, the counts and the longest step of the article hold as they are. On it stand the drift of argon through helium, a mixture spun up in a cylinder, and two gases left to mix (Tests 7, 12 and 13). The collision step on many processors (Test 15) is yet to come. [build-plan.md](build-plan.md) says what will be built, in what order, and how it will be checked.

To run the checks, with [Rust](https://www.rust-lang.org/tools/install) installed:

```bash
cargo test
```

To run a test of the article and get its result as JSON (here Test 1, a beam into a gas at rest):

```bash
cargo run --release -p hdsmc-tests -- 1
```

Every number of a test can be set by its name, and the result written to a file (here the viscosity of hard spheres, for two methods at two steps):

```bash
cargo run --release -p hdsmc-tests -- 5 --gas hard-spheres --methods bird,hdsmc-2 --steps 0.1,0.3 --out viscosity.json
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

## Article

[A high-order Monte Carlo algorithm for the direct simulation of Boltzmann equation](https://pouyan.ai/publications/high-order-dsmc), at pouyan.ai.

The article is the specification for this code.
