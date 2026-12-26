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
| `test-3.json` | 3 | The relaxation known for all time, followed to the time 9 in one cell at the steps 0.1, 0.3 and 0.5, in 160 runs of a million particles: the fourth moment of the speed and the share of the fast particles, with what each method is to give for the first |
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

The tests of one cell and the beam through a slab are run in the reader's browser, and need no file here; `test-3.json`, `test-7.json` and `test-8.json` are longer runs of three of them.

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

The same folder holds the experiment of step 13 (build-plan.md, Section 7): a whole flow on the cards, with its flight, its walls and its cells, for the sheared gas, the shear wave and the wall set in motion of Tests 5 and 10, made by the `flow_` programs of the folder `gpu`. Every file has the 135 checks that its card made before its runs. On a card the particles of a cell end in no set order when they are put side by side, so a run made again has its numbers within their scatter and not digit for digit.

| File | What was run |
|---|---|
| `flow-final-H100-F1-1e+09.json`, `-F1-1e+08` | Block F1, cells: the sheared gas of a billion particles and of a hundred million at the step 0.3, in cells of 50 particles to 5 million, for the six contestants |
| `flow-final-H100-F2-1e+09.json` | Block F2, step: a billion particles at the step 0.1 and at the longest step (0.5, and 0.4 for the third order), in cells of 500 and of 500 000 |
| `flow-final-H100-F3-1e+07.json` | Block F3: ten million particles in cells of 500 and of 50 000 |
| `flow-final-H100-F4-1e+09-0.json` to `-2`, `-F4-1e+08-0` to `-2` | Block F4, a flow that changes: the wall set in motion taken to the time 100 at the steps 0.1, 0.3 and 0.5, in cells of 500 and in one copy of the flow, with the momentum given to the gas and its velocity at the times 25, 50 and 100 |
| `flow-final-H100-F5-1e+08-0.json` to `-3` | Block F5, accuracy: the shear wave of a hundred million particles at the steps 0.1 to 0.4, eight runs each, with the viscosity and the seconds to the end |
| `flow-final-H100-F6-7e+05.json`, `-F6-7e+07` | Block F6, cost: a collision of 10 000 turns with a hundred thousand collisions a step and with ten million |
| `flow-final-B200-F7-1e+09.json`, `-F7-2e+09` | Block F7, the second card: one and two billion particles on a B200 |
| `flow-final-H100-V-1e+08.json` | The sheared gas settled and measured, for four contestants, and with the walls at half their speed for two |
| `flow-first-H100-F6-7e+05.json`, `-F6-7e+07` | Block F6 as it was first run, before the rounds were given threads with no pair left idle: kept because it is what led to that change (build-plan.md, Section 7) |
| `flow-tables.txt` | The tables of all of it, as `python3 gpu/flow_analysis.py results/gpu/flow-final-*.json` prints them |

The same folder holds the experiment of step 14 (build-plan.md, Section 7): the other gases, the mixture and the other flows of the solver's tests on the cards, made by `second_matrix.py` of the folder `gpu`. Every file has the 197 checks that its card made before its runs. The runs of one size of gas are in one file or shared out among a few, and a run says its block, its flow, its gas and what it is (`timing`, or what a run to its end was measured by).

| File | What was run |
|---|---|
| `second-H100-1e+09-0.json` to `-3` | The runs of a billion particles: the timings of a whole step in the blocks G (the gases), H (heat), B (the beam), D (the drift), M (mixing), T (the torque) and S (the mixture spun up), and the runs to their end of the heated gas, the beam, the drift, the torque at its fastest speed and the mixture spun up |
| `second-H100-1e+08-0.json`, `-1` | The runs of a hundred million particles to their end: the shear wave in four gases, the heated hard spheres, the two gases left to mix, the torque at four speeds and the mixture spun up |
| `second-B200-1e+09.json` | Block R: a whole step of the vortices with a billion particles, in the cells of 42 particles of the solver's Test 11 and in one copy of the flow |
| `second-after-H100-1e+09-0.json`, `-1`, `-1e+08`, `second-after-B200-1e+09.json` | Every run of the third order, made again after its third round was mended (build-plan.md, Section 7). These take the place of the runs of the third order in the files above, which are kept because they are what led to the change |
| `second-after-H100-1e+07-0.json` to `-3` | Block R to its end: the vortices of Test 11 with 12 million particles, twenty copies of the solver's gas, to the time 20 000 at the speeds 1.5, 1.9, 2.1 and 2.3 for four contestants, with the strength of the rings of every copy, their growth and the torque |
| `second-L4-checks.json` | The 206 checks alone, the long ones with them, on an L4 |
| `second-tables.txt` | The tables of all of it, as `python3 gpu/second_analysis.py results/gpu/second-H100-*.json results/gpu/second-B200-*.json results/gpu/second-after-*.json` prints them |

The same folder holds the experiment of step 15 (build-plan.md, Section 7): a gas whose collisions are followed along their path, made by `path_matrix.py` of the folder `gpu`.

| File | What was run |
|---|---|
| `path-H100-1e+05.json`, `-1e+06-0`, `-1`, `-1e+07-0` to `-2`, `-1e+08` | The timings of a whole step: block P1 (a hundred thousand particles to a hundred million in cells of 500), P2 (cells of 50 to 50 000), P3 (Bird's scheme at steps of 0.6 to 9.6 and the orders at their longest) and P4 (paths in strides a quarter as long), each with the paths in steps of time and in steps of way |
| `path-wave-H100-5e+07-0.json` to `-3` | Block P5: the shear wave of 50 million particles to its end, for the viscosity of every contestant at every step it was timed at, and the seconds to the end |
| `path-tables.txt` | The tables of all of it, as `python3 gpu/path_analysis.py results/gpu/path-H100-*.json results/gpu/path-wave-H100-*.json` prints them |

These files have the 62 checks of that experiment as they came out on the card.

The same folder holds the experiment of step 16 (build-plan.md, Section 7): the gas of step 15 with a step made in parts and with rounds that do not wait for their slowest pair, blocks P6 and P7 of `path_matrix.py`.

| File | What was run |
|---|---|
| `path-lean-one-H100-1e+06.json`, `-1e+07.json` | Block P6 with a million and with ten million particles, each on one card: a whole step of 2.4 for each order in parts, with its rounds waiting and with every way open to it, against Bird's scheme with one thread to a cell and in batches at the steps 1.2, 2.4 and 4.8; cells of 500, and of 50 and 50 000 at ten million |
| `path-lean-H100-1e+08.json` | Block P6 with a hundred million particles |
| `path-lean-H100-5e+07.json` | Block P7: the shear wave of 50 million particles to its end, on one card, for Bird's scheme at 1.2 and 2.4, the orders in parts at 2.4, and the second and third order at their longest step |
| `path-parts-H100-5e+07-0.json` to `-2` | Block P7 as it was first run, on three cards, before the rounds that do not wait were built again: every round waited. A second sample of each viscosity |
| `path-parts-tables.txt` | The tables of both, as `python3 gpu/path_analysis.py` prints them for the first four files and for the last three |

These files have the 71 checks of that experiment as they came out on the card.

The same folder holds what was run for the paper (the folder `paper`): the shock wave, made by `shock_matrix.py`; the orders 2 and 3 made of steps of Nanbu's scheme as the stages of a Runge-Kutta method, beside H-DSMC; and a picture of the vortices.

| File | What was run |
|---|---|
| `shock-H100-2e+07-0.json` to `-2` | Blocks W1 and W2: shock waves of 20 million particles in two gases of variable hard spheres, at Mach numbers from 1.55 to 9 and at the steps 0.1 to 1.6, with the profile of each wave, its thickness and its asymmetry |
| `shock-argon-H100-2e+07-0.json` to `-5` | Block W3: the same in argon whose collisions are followed along their path |
| `shock-own-H100-2e+07-0.json` to `-4`, `shock-own-H100-1e+08.json` | Block W6: the same in argon with its own force, as quantum mechanics gives it (`argon_force.py`), in the place of that of Lennard-Jones, at fifteen Mach numbers for the third order and nine for the others; and the velocities along the wave at Mach 8 with a hundred million particles |
| `shock-pictures-H100-1e+08-0.json`, `-1` | Block W4: the distribution of the velocities along the wave, with a hundred million particles |
| `beside-H100-K.json` | Block K of `experiment.py`: a billion particles in one cell taken to two mean collision times by both at the orders 2 and 3, at two steps to twenty-four, eight times each, with the fourth moment of the speed |
| `beside-H100-L.json` | Block L: a step of both timed beside Bird's scheme in batches, with a million particles to a billion |
| `stages-H100-2e+07.json` | Block W5: both in shock waves of the model gas and of argon |
| `path-again-2-H100-1e+06.json`, `-1e+07`, `-1e+08`, and the same for `-3`, `-4` and `-5` | Blocks P6 and P8 four times more, each round with its own seed on a card of its own: the timings of argon followed along its path, with the force of Lennard-Jones (P6, for the error of those of step 16) and with argon's own (P8) |
| `vortex-H100-1e+07.json`, `vortex-2-H100-1e+07.json`, `vortex-3-` | Block V of `second_matrix.py`: the field of the vortices of Test 11 in one copy of 12 million particles, above the critical speed and between the critical speed of the gas and that of Nanbu's scheme, with three seeds |
| `stream-H100-2e+07-0.json` to `-3`, `-3e+08`, `-4e+07`, `-5e+06`, `-6e+07`, `-8e+07` | The matrix of `stream_matrix.py`: argon at Mach 10 past a cylinder, at three densities, in finer and coarser cells, at longer steps and with up to 307 million places for particles: the drag, the heat, and the pressure, the friction and the heat along the wall |
| `stream-pictures.npz` | The density, the velocity, the temperature and the Mach number in every cell of eight of those runs, the mean of their seeds, as `stream_pictures.py` took them out of the files above |
| `stream-settle-H100-6e+07.json` | The cylinder at the highest density by Bird's scheme, settled for 146 and for 480 units of time, where the runs above settled for 240: the pressure behind the cylinder is still rising, and the drag at 240 is 0.08% too high |
| `sparta-H100-speed.json` | The sheared gas in SPARTA, the DSMC code of Sandia: 10 and 100 million particles in cells of 50 to 50 000, with two ways to list the particles of a cell and three intervals between putting them in order |
| `sparta-H100-beside-1.json`, `-2`, `-3` | The same gas in SPARTA (four settings, the list "flat" among them) and in our code (under `ours`), in turn on one card, on three cards: the numbers of the paper |
| `sparta-H100-cylinder-4e7.json`, `-2e7`, `sparta-laptop-cylinder.json` | The flow past the cylinder in SPARTA: the highest density on the card with two numbers of particles, the two lower ones on a laptop |
| `sparta-H100-cells-0.05.json`, `-0.01` | The same in cells under half a mean free path wide |
| `sparta-H100-trial.json`, `-options` | Short runs for the choice of the options. The flows had not settled: they are timings only |
| `path-lengths.json` | How many steps the paths of 400 000 colliding pairs of argon take, made on a laptop by `path_lengths.py` |

Every file has the card, the versions, the 92 checks as they came out on that card before its runs, and then its runs. A run has its contestant and its gas; the seconds of each of its three sets of timed steps (`sets`) and the least of them for one step (`seconds_per_step`); the time the host took to lay a step out, which is not in those (`host_seconds_per_step`); the parts of a step; for Bird's scheme in batches the way that was the fastest and the number of batches; and after each of its first steps the stress and the heat flux that were left, beside what the scheme is to leave by Eq. (34), what its own layout leaves, and what the Boltzmann equation leaves. `timed_on_a_part` marks the runs of Bird's scheme with one thread to a cell that would have taken more than 15 seconds a step: a part of a step was timed and scaled to the whole.

The same folder holds the molecules that turn, nitrogen and carbon dioxide, each by its own force from quantum mechanics (Hellmann 2013 and 2014), whose collisions are followed along their path: blocks M1 to M12 of `molecule_matrix.py` of the folder `gpu`, with Bird's scheme in batches and the orders 2 and 3 (`gpu/README.md`, "Molecules that turn"). Every file has the checks that its card made before its runs (105 in the first files of nitrogen, 132 in the rest), and then its runs. A run says its block, its gas, its temperature and what it measured (`what`). The paper reads these files with `paper/second/molecules.py`, which names the six timings that it leaves out and why.

| File | What was run |
|---|---|
| `molecules-M1-H100-1e+06.json`, `molecules-CO2-M1M2-H100-1e+06.json` | Block M1, one collision: pairs of nitrogen and of carbon dioxide at 300 and 6000 K, with the energy before and after |
| `molecules-M2-H100-4e+05.json`, `molecules-CO2-M1M2-H100-4e+05.json` | Block M2: how many steps the paths of colliding pairs take, at 300, 1000 and 6000 K |
| `molecules-M3-tenth-H100-1e+06.json`, `-1`, `-2`, `molecules-CO2-M3-300K-H100-1e+06.json`, `-1000K` | Block M3, the gas at rest: a million molecules, whose flight and turning are to stay at one temperature |
| `molecules-M4-H100-1e+06-0.json`, `-1`, `molecules-M4-3000K-H100-1e+06-0.json`, `-1`, `molecules-CO2-M4-300K-H100-1e+06.json`, `-300K-rest`, `-1000K`, `-2000K` | Block M4, the turning cold at first: how the temperature of the turning comes up to that of the flight |
| `molecules-M5-300K-H100-1e+06.json`, `-1000K` | Block M5, the viscosity of nitrogen by a shear wave, at 300 and 1000 K, for Bird's scheme and the order 3 |
| `molecules-M6-mach2.0-H100-1e+06.json`, `-mach6.1` | Block M6, shock waves in nitrogen at Mach 2.0 and 6.1, with the profiles of the density and of the two temperatures, against Alsmeyer (1976) |
| `molecules-M9M11-H100-1e+06.json`, `-1e+07`, `molecules-M9M10-again-H100-1e+07.json`, `molecules-CO2-M9-a-H100-1e+07.json`, `-b`, `-again` | Blocks M9 (the size of the gas) and M11 (each idea of the step alone): the timings of a whole step. The files marked `again` hold the runs made again after the trial of the ways of Bird's scheme ran out of time in the first ones |
| `molecules-M10-small-H100-1e+07.json`, `-large` | Block M10: the timings in cells of 50 and of 50 000 |
| `molecules-M12-H100-1e+07.json` | Block M12: the timings of nitrogen at 6000 K |
| `molecules-H100-checks-stopped.txt` | The first checks of the molecules on a card, stopped by hand after 24 minutes, as the card printed them |
| `settled-checks-laptop.txt` | The checks of a cell that begins settled, as `python3 gpu/settled_checks.py` printed them on a laptop: no card, and no run of the paper |

The folder `molecule-matrix` holds the state of the whole matrix as it was followed: which runs are done and which were dropped (`status.json`), notes on what each block found (`notes.json`), and a page that shows both (`index.html`, written by `gpu/molecule_status.py`).
