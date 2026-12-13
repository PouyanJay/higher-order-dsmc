# higher-order-dsmc

A solver for the high-order direct simulation Monte Carlo method (H-DSMC) for rarefied gas flows, and the tests that show what the order of its collision step is worth.

**Status: the eight steps of the article's tests are built, and the four steps that come after them**, on what the method is for ([build-plan.md](build-plan.md), Section 10). The collision step of H-DSMC is in [crates/hdsmc](crates/hdsmc), in full for one gas in one cell: any order, Maxwell molecules, hard spheres and variable hard spheres, with its checks against the exact answers of Section 2.9 of the article, in cells of a hundred thousand particles and in cells of four. In small cells, and at the longest step of an order, the step does four things that the article does not describe; [build-plan.md](build-plan.md) says what they are and why (Section 3, and the first of the open decisions). A cell can be too small for its order. The step does not refuse it: it counts, the tally of a run adds the counts up, and a run that counted more than one in a thousand collisions is failed. The two schemes it is compared with, Bird's DSMC and Nanbu's scheme, are in [crates/baselines](crates/baselines), written apart from it and checked against the same exact answers. The fifteen tests are in [crates/tests](crates/tests). The six of a single cell (Tests 1 to 4, 7 and 14) and the beam through a slab of gas (Test 8) run in a browser as they do on a laptop, to the last digit: [crates/browser](crates/browser) compiles them to a WebAssembly kernel, and [web](web) is the TypeScript that loads it, runs a test off the main thread, and hands a page the result. The gas between two planes, with its walls and both ways of taking flight and collisions in turn, is in the solver ([crates/hdsmc/src/planes.rs](crates/hdsmc/src/planes.rs)), and on it stand the viscosity, the heat conduction and the wall set in motion (Tests 5, 6 and 10), which take minutes and are run ahead of time: their results are in [results](results). The gas between two cylinders, followed along the radius alone or along the radius and the axis, is in the solver too ([crates/hdsmc/src/cylinders.rs](crates/hdsmc/src/cylinders.rs)), and on it stand the torque between two cylinders and the vortices that form between them when the inner one turns fast enough (Tests 9 and 11), which take hours. The step is carried over to a mixture of gases too ([crates/hdsmc/src/mixture.rs](crates/hdsmc/src/mixture.rs); the derivation is in [build-plan.md](build-plan.md), Section 3, and in Section 3.3 of the article): every gas of a cell is given one rate of collision, after which the mixture is one gas of particles that carry the name of their gas, and the probabilities, the counts and the longest step of the article hold as they are. On it stand the drift of argon through helium, a mixture spun up in a cylinder, and two gases left to mix (Tests 7, 12 and 13). The collisions of a step can be made on several processors at once ([crates/hdsmc/src/side_by_side.rs](crates/hdsmc/src/side_by_side.rs)): within a round of H-DSMC no particle is in two pairs, so the pairs of a round do not wait for one another, and a seed gives the same gas on any number of processors. Test 15 times that step in one cell of millions of particles, against Bird's scheme on one processor and against Bird's scheme on the same processors, with its pairs sorted into batches that are made at once ([crates/baselines/src/bird_in_batches.rs](crates/baselines/src/bird_in_batches.rs)). On a laptop the second order is 2.6 to 3.1 times as fast as the first of these and 7 to 40% faster than the second, and slower than it in a cell of fewer than a million particles ([build-plan.md](build-plan.md), Section 7). Beyond the article, the time relaxed Monte Carlo method of Pareschi and Russo is a baseline too ([crates/baselines/src/time_relaxed.rs](crates/baselines/src/time_relaxed.rs)), built from two later texts of its authors, and two tests set it and the exact weights beside H-DSMC at steps of up to five mean collision times (Tests 16 and 17). At the steps that H-DSMC takes it is nearer than the time relaxed method of the same order, in one cell and from a quarter of a mean collision time on in a flow; the time relaxed method goes on to longer steps, where its viscosity is that of the step and not of the gas; and the exact weights, which are H-DSMC with every term kept, give what Bird's scheme gives ([build-plan.md](build-plan.md), Section 7, what step 9 shows). That the collision step is of the order $m$ is proved, in [error-bound.md](error-bound.md): one step is off by a known constant times $\zeta^{m+1}$ at the most and a fixed time by a constant times $\zeta^m$, for any gas whose collision rate has a bound. Test 18 checks it for the orders 1 to 5, from the probabilities of the solver and with particles, which show the error of the first three orders in the stress and are on the exact answer to a part in $10^5$ for the fourth and fifth ([build-plan.md](build-plan.md), Section 7, what step 10 shows). Whether the method carries over to charged particles is worked out in [charged-particles.md](charged-particles.md). It does, as a scheme: what the schemes of plasma physics make of a plasma is a gas whose pairs all collide at one rate ([crates/hdsmc/src/charged.rs](crates/hdsmc/src/charged.rs)), and every collision step takes it. But that gas is itself off the plasma by the first order of the time for which a pair is kept, which no collision step removes, and at the same cost H-DSMC is not nearer the plasma than the schemes of Takizuka and Abe and of Nanbu: Test 19 measures it, and finds that how the angle of a collision is drawn counts for far more than the method ([build-plan.md](build-plan.md), Section 7, what step 11 shows). The collision step alone is also run on a graphics processor, as an experiment in a folder of its own that the crates know nothing of ([gpu](gpu); it needs Python, a C compiler and CuPy). On an H100, with a hundred million to a billion particles in one cell, a step of H-DSMC of the second or third order takes a third of the time of Bird's scheme made in batches that give Bird's gas to the last bit, with an error at two mean collision times that is under the scatter of a billion particles from the third order at a step of a quarter on. Nanbu's scheme is as fast, since the speed is that of making pairs in rounds, and far less accurate; cut into the 160 steps that make it as accurate, it is 9% slower with a billion particles and 39 times slower where a collision is costly and a step holds a hundred thousand of them. In many cells H-DSMC is 1.4 to 2.0 times as fast as Bird's scheme at an equal step, and with a costly collision and ten million of them a step nothing is ahead ([build-plan.md](build-plan.md), Section 7, what step 12 shows; the numbers are in [results/gpu](results/gpu)). [build-plan.md](build-plan.md) says what will be built, in what order, and how it will be checked.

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
