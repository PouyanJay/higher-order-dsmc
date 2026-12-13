# results

The results of the tests that are run ahead of time, each as the command line runner wrote it: one JSON file for each run of a test, with the test, the gas, the seeds, every parameter, the version of the code, and for each method and step the measured numbers with their mean, their spread and the error of the mean, the exact answer, what the method is to give, and what its collision steps counted. [../web/src/types.ts](../web/src/types.ts) has the shape of a file, under `TestResult`.

To make them again, which takes about sixteen hours on a laptop of ten processors (nine for the tests of the article, of which three without Tests 9 and 11, six for Tests 16 and 17, three quarters of an hour for Test 18 and a quarter of an hour for Test 19):

```bash
sh results/make.sh
```

or only those of some tests:

```bash
sh results/make.sh 5 10
```

The same commands give the same files on every machine, whatever the number of its processors: a run is known by its seed alone. The files of Test 15 are the one exception. Their numbers are times, and belong to the machine that they were made on: a laptop of ten processors, four fast and six slow, that did nothing else. Made again, they differ in every digit, here as on any other machine.

| File | Test | What was run |
|---|---|---|
| `test-4-tail-nanbu-0.5.json`, `-0.3`, `-0.1` | 4, the tail | One step of Nanbu's scheme, in 600, 4000 and 100 000 runs of 50 000 particles: as many as it takes to see its error in the fast particles above the scatter |
| `test-4-tail-hdsmc-2-0.5.json` | 4, the tail | The same for the second order at its step of 0.5, in 40 000 runs |
| `test-5-maxwell-molecules.json` | 5 | The viscosity of Maxwell molecules, in a sheared gas and by a shear wave, for each method at the steps 0.1, 0.3 and 0.5, and at a very short step |
| `test-5-hard-spheres.json` | 5 | The same for hard spheres, at the steps 0.3 and 0.5, with 0.1 as the very short step |
| `test-6-maxwell-molecules.json` | 6 | The heat conduction and the Prandtl number of Maxwell molecules |
| `test-6-hard-spheres.json` | 6 | The same for hard spheres |
| `test-8.json` | 8 | The beam through a slab of gas, with 64 runs of 20 000 particles where a page makes 4 of 6000, at the three steps |
| `test-10-maxwell-molecules.json` | 10 | The wall set in motion over Maxwell molecules, for each method at each step with both splittings |
| `test-10-hard-spheres.json` | 10 | The same over hard spheres |
| `test-9.json` | 9 | The torque between Kuhlthau's cylinders with the wider gap, in variable hard spheres, for each method at each step and at a very short step, at four speeds of the inner cylinder |
| `test-11.json` | 11 | The vortices between the same cylinders in a gas twice as dense: their strength, their growth rate, the torque and the critical speed, for each method at the step 0.3 and at a very short step, at four speeds |
| `test-7.json` | 7 | The drift of argon through helium in one cell, with 96 runs of 200 000 particles where a page makes 4 of 40 000, for each method at each step |
| `test-12.json` | 12 | Argon and helium spun up in a cylinder: how nearly the gas turns with the cylinder and how far the gases have come apart along the run, the time that each takes, and the gas at the end, for each method at each step and at a very short step |
| `test-12-fast.json` | 12 | The same at the speed of the article's wall, 3.635 thermal speeds, in a cylinder of the radius 20: the separation of a fast rotation, where the argon ends 160 000 times denser at the wall than at the axis, against the exact final state |
| `test-13.json` | 13 | Argon and helium left to mix along a tube: the first mode of the share of argon along the run, the share along the tube at three times, and the diffusion coefficient, for each method at each step and at a very short step |
| `test-15.json` | 15 | The time of a collision step in one cell of 4 million particles on 1, 2, 3, 4, 6, 8 and 10 processors, at the three steps: H-DSMC of the first three orders with the collisions of a round made at once, and Bird's scheme with its pairs sorted into batches, against Bird's scheme on one processor |
| `test-15-small-cell.json`, `test-15-large-cell.json` | 15 | The same at the step 0.3 in cells of 400 000 and of 10 million particles, on 1, 2, 4 and 8 processors |
| `test-16-planes.json` | 16 | The sheared gas and the shear wave of Test 5 with the exact weights as a fifth method, at the steps 0.1, 0.3, 0.5, 1 and 2, each method at the steps that it takes, with 2000 particles in a cell |
| `test-16-radial.json` | 16 | The cylinders of Test 9 as that test has them, for the exact weights alone: the other methods are in `test-9.json`, run for run |
| `test-16-radial-long-steps.json` | 16 | The same cylinders for Bird's scheme and the exact weights at the steps 1 and 2, with 2000 particles in a cell, at two of the four speeds |
| `test-16-axisymmetric.json` | 16 | The vortices of Test 11 as that test has them, for the exact weights alone at the step 0.3: the other methods are in `test-11.json`. The cells of that test are too small for the exact weights, which counted 1.7 in a thousand collisions, and the file says so |
| `test-17.json` | 17 | The relaxation of Test 3 followed to the time 5 at steps of 0.1 to 5 mean collision times, in 32 runs of a million particles: the four methods of every comparison, the exact weights, and the time relaxed Monte Carlo method of the first three orders, with what the steps cost |
| `test-17-planes.json` | 17 | The sheared gas of Test 5 at the same six steps, for the same methods without the exact weights: the viscosity over that of the theory |
| `test-17-planes-125-in-a-cell.json`, `-250-`, `-1000-` | 17 | The same sheared gas at the step 0.1 with 125, 250 and 1000 particles in a cell, where the file above has 500, for Bird's scheme and the time relaxed method of the first order |
| `test-18.json` | 18 | The bound on the error of the time step: H-DSMC of the orders 1 to 5 in one cell of Maxwell molecules, in 4000 runs of 100 000 particles. The stress and the share of the particles that have not collided, after one step and at the time 2, at steps from the longest of each order down to a twelfth of a mean collision time; and, as lines without particles, the errors that the probabilities of the step give, with their bounds |
| `test-18-high-orders.json` | 18 | The same for the third, fourth and fifth order alone at steps of a half to a sixth, in 1250 runs of 4 million particles, where their errors are small enough to need them |
| `test-19.json` | 19 | Charged particles of one kind coming to rest, in 100 runs of 250 000 particles: what is left of the difference of the temperatures at the time 1, for Nanbu's scheme with every particle in one pair, Bird's scheme and H-DSMC of the second and third orders, each with four ways of drawing the angle of a collision, with pairs kept for the time over 10 to 160 |

With hard spheres a step of the same collision fraction is 3.7 times shorter than with Maxwell molecules (build-plan.md, Section 11, item 3), so the methods are run at 0.3 and 0.5 there, and 0.1 is the very short step.

The tests of one cell and the beam through a slab are run in the reader's browser, and need no file here; `test-7.json` and `test-8.json` are longer runs of two of them.

Tests 16 and 17 are beyond the article (build-plan.md, Section 10, step 9). Each makes the runs of an earlier test again, by the code of that test, and its files are laid out as those of that test are; `like_test` among the parameters says which. Test 19 is the last of them (step 11): in its file the `x` of a curve is the time for which a pair is kept, `exact` is what the plasma leaves, a number made by runs that has an error of its own among the parameters, and the lines are how far the gas that a scheme of pairs makes is under the plasma in the rate at the start ([../charged-particles.md](../charged-particles.md)). Test 18 is beyond the article too (step 10): it checks the bounds that [../error-bound.md](../error-bound.md) proves. In its files `off` is what was measured less the exact answer, `predicted` is what the scheme gives, and the notes say at which steps the error of the particles stands clear of their scatter and with which slope.

The gas of Tests 7, 12 and 13 is argon and helium as Maxwell molecules (build-plan.md, Section 7); Tests 12 and 13 refuse a request for another gas.

In a mixture every method selects a pair in proportion to the bound of its two gases, and `collisions` counts the pairs selected, so the counts of two methods can be set side by side (build-plan.md, Section 3).

## gpu

The folder `gpu` holds the experiment of step 12 (build-plan.md, Section 7), which is not a test of the runner: the collision step alone on a graphics processor, made by the programs of the folder `gpu` at the root, on rented cards. Its numbers are times, as those of Test 15 are, and belong to the cards that they were made on, an H100 of 80 GB and a B200. Made again, the times differ in their last digits and the gases do not: a run is known by its seed.

| File | What was run |
|---|---|
| `final-H100-A-small.json`, `-A-1e+08`, `-A-1e+09` | Block A, size: one cell of a million, ten million, a hundred million and a billion particles at the steps 0.1, 0.3 and 0.5, for the seven contestants |
| `final-H100-B.json` | Block B, layout: a hundred million particles in 100, 10 000 and a million cells at the step 0.3 |
| `final-H100-C.json` | Block C, cost: one cell of 400 000 and of 40 million particles at the step 0.5, with a collision of 1, 100 and 10 000 turns |
| `final-H100-D.json` | Block D, accuracy: a billion particles taken to two mean collision times by the orders 1 to 5 at five steps each, by Nanbu's scheme at four shorter ones and by Bird's scheme, 16 times each |
| `final-B200-E.json` | Block E, the second card: three gases of A and C on a B200, without Bird's scheme of one thread to a cell |
| `final-H100-checks.json` | The 92 checks alone, with a billion particles and four seeds |
| `tables.txt` | The tables of all of it, as `python3 gpu/analysis.py results/gpu/final-*.json` prints them |

Every file has the card, the versions, the 92 checks as they came out on that card before its runs, and then its runs. A run has its contestant and its gas; the seconds of each of its three sets of timed steps (`sets`) and the least of them for one step (`seconds_per_step`); the time the host took to lay a step out, which is not in those (`host_seconds_per_step`); the parts of a step; for Bird's scheme in batches the way that was the fastest and the number of batches; and after each of its first steps the stress and the heat flux that were left, beside what the scheme is to leave by Eq. (34), what its own layout leaves, and what the Boltzmann equation leaves. `timed_on_a_part` marks the runs of Bird's scheme with one thread to a cell that would have taken more than 15 seconds a step: a part of a step was timed and scaled to the whole.
