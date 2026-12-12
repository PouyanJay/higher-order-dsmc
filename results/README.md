# results

The results of the tests that are run ahead of time, each as the command line runner wrote it: one JSON file for each run of a test, with the test, the gas, the seeds, every parameter, the version of the code, and for each method and step the measured numbers with their mean, their spread and the error of the mean, the exact answer, what the method is to give, and what its collision steps counted. [../web/src/types.ts](../web/src/types.ts) has the shape of a file, under `TestResult`.

To make them again, which takes about eight hours on a laptop of ten processors (an hour and a half without Tests 9 and 11):

```bash
sh results/make.sh
```

or only those of some tests:

```bash
sh results/make.sh 5 10
```

The same commands give the same files on every machine, whatever the number of its processors: a run is known by its seed alone.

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

With hard spheres a step of the same collision fraction is 3.7 times shorter than with Maxwell molecules (build-plan.md, Section 11, item 3), so the methods are run at 0.3 and 0.5 there, and 0.1 is the very short step.

The tests of one cell and the beam through a slab are run in the reader's browser, and need no file here; `test-8.json` is the longer run of the same test.
