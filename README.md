<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/idea-dark.png" />
  <img src="docs/idea-light.png" width="820" alt="Eight particles in three stacks of sheets. In Bird's scheme a pair waits for the earlier pairs of its two particles, which takes seven turns. In Nanbu's scheme no particle is in two pairs, in one turn. H-DSMC makes the collisions in three rounds of separate pairs." />
</picture>

# H-DSMC

**Gas collisions that are accurate and independent at once, so a GPU can make them side by side.**

[![License: MIT](https://img.shields.io/badge/License-MIT-2e6cca?style=flat-square)](LICENSE)
[![Rust](https://img.shields.io/badge/Rust-stable-000000?style=flat-square&logo=rust&logoColor=white)](rust-toolchain.toml)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12+-3776AB?style=flat-square&logo=python&logoColor=white)](paper/pyproject.toml)
[![CUDA](https://img.shields.io/badge/GPU-CUDA-76B900?style=flat-square&logo=nvidia&logoColor=white)](gpu)
[![Paper](https://img.shields.io/badge/Paper-PDF-b31b1b?style=flat-square)](paper/tex/main-2.pdf)

</div>

A gas too thin for the equations of fluid flow is simulated as particles that fly and, within small
cells, collide. On a GPU the flight is easy and the collisions are the hard part: in the standard
scheme, Bird's, the collisions of a cell wait for one another. H-DSMC, the high-order direct simulation
Monte Carlo method, makes the collisions of a time step in a few rounds of independent pairs. This
repository holds its solver, the experiments on GPUs, every result, and the paper.

## How it works

1. **Rounds.** The collisions of a step are made in $m$ rounds. Within a round no particle is in two
   pairs, so every pair of a round can be made at once.
2. **More than one collision.** A particle that has collided in one round can collide again in the
   next. How many particles each round takes, and from which, has a closed form for any order $m$.
3. **On a GPU.** The rounds are laid out beforehand, a long step is made in parts, and no round waits
   for the slowest collision of the one before.

What that gives, and what it is held against:

| | |
|---|---|
| Order | Any order $m$ in $m$ rounds. The error of one step is at most a known constant times $\zeta^{m+1}$, where $\zeta$ is the collision fraction of the step ([error-bound.md](error-bound.md)) |
| Cost | Every order makes the same number of collisions as the classic schemes |
| Gases | Maxwell molecules, hard spheres, variable hard and soft spheres, mixtures of argon and helium; argon, nitrogen and carbon dioxide by their forces from quantum mechanics, each collision followed along its path |
| Flows | One cell, a sheared gas, a heated gas, a wall set in motion, shock waves, the flow past a cylinder at Mach 10, vortices between two cylinders, a spun mixture |
| Compared with | Bird's DSMC (one thread to a cell, and in batches), Nanbu's scheme, the time relaxed Monte Carlo method, and [SPARTA](https://github.com/sparta/sparta) |

The method is specified by the article
[A high-order Monte Carlo algorithm for the direct simulation of Boltzmann equation](https://pouyan.ai/publications/high-order-dsmc).

## Where it stands

The numbers are those of the paper, each read from the files of [results](results). The times were
measured on an H100.

| | |
|---|---|
| Order of the collision step | proved for every order; the particles show the orders 1 to 4 |
| Viscosity, heat conduction, diffusion | one formula says what the time step does to them: 293 of 301 values measured in ten flows are within one percentage point of it |
| Collisions alone | about three times as fast as Bird's scheme in batches, with up to a billion particles |
| A whole flow, cheap collision | about 1.3 times as fast in cells of 500 particles and more |
| Shock waves in argon, Mach 2 to 9 | the density is the measured one to 0.5 to 0.8% of its rise, with nothing fitted; reached 1.25 to 2.0 times as fast as by Bird's scheme |
| Nitrogen and carbon dioxide | the gas of Bird's scheme, within or near the scatter of single runs, 2.1 to 2.5 times as fast as his scheme at its fastest step |
| Beside SPARTA | the step of a sheared gas is 2.8 to 3.4 times as fast with many cells; most of that is owed to the code, not to the method |
| Not gained | accuracy: the scheme is as accurate as Bird's, not more. It gains little or nothing in small cells with cheap collisions |
| Charged particles | the method carries over as a scheme, and at the same cost it is not nearer the plasma than the schemes of Takizuka and Abe and of Nanbu ([charged-particles.md](charged-particles.md)) |

[build-plan.md](build-plan.md) has what each step of the work showed, and [gpu/README.md](gpu/README.md)
what each experiment on a GPU found.

## Quick start

The solver, with [Rust](https://www.rust-lang.org/tools/install):

```bash
cargo test                                 # the checks of the solver and its baselines
cargo run --release -p hdsmc-tests -- 1    # Test 1 of the article, its result as JSON
```

Every number of a test can be set by its name, and the result written to a file:

```bash
cargo run --release -p hdsmc-tests -- 5 --gas hard-spheres --methods bird,hdsmc-2 --steps 0.1,0.3 --out viscosity.json
```

The GPU experiments, checked on a laptop (Python and a C compiler) and run on a rented card through
[Modal](https://modal.com):

```bash
python3 gpu/flow_checks.py 2000000 1000000              # the checks of a flow on a laptop, about a minute
modal run gpu/flow_modal.py --what checks --card L4     # the same checks on a card
```

No run is made on a card unless every check passes there first. [gpu/README.md](gpu/README.md)
describes each experiment, how it is run and what it found.

The paper, with [uv](https://docs.astral.sh/uv) and TeX Live ([paper/BUILD.md](paper/BUILD.md)):

```bash
cd paper
uv sync && sh second/make.sh    # every figure and table, from the result files
cd tex && latexmk -pdf -interaction=nonstopmode -halt-on-error main-2.tex
```

The tests of one cell and the beam through a slab of gas also run in a browser, to the last digit of the native build, with
[Node](https://nodejs.org) ([web/README.md](web/README.md)):

```bash
cd web && npm install && npm run build && npm test
```

The solver gives the same gas for the same seed on any machine and any number of processors. Times
belong to the machine that they were measured on, and a flow made again on a GPU has its numbers within
their scatter, not digit for digit.

## Layout

| | |
|---|---|
| `crates/hdsmc` | The solver: the collision step of any order, gases and mixtures, the gas between two planes and between two cylinders |
| `crates/baselines` | Bird's DSMC, Bird's scheme in batches, Nanbu's scheme and the time relaxed Monte Carlo method, written apart from the solver |
| `crates/tests` | The nineteen tests and their command line runner |
| `crates/browser`, `web` | The WebAssembly kernel and the TypeScript that runs a test in a page |
| `gpu` | The experiments on GPUs: the kernels in CUDA and in C, the flows, the checks made before every run, and the inputs of SPARTA |
| `results` | Every result as its run wrote it ([results/README.md](results/README.md)) |
| `paper` | The paper, its figures and tables and the programs that draw them ([paper/README.md](paper/README.md)) |
| `build-plan.md`, `error-bound.md`, `charged-particles.md` | What was built and what it showed, the proof of the order, and the method for charged particles |

## Paper

*Accurate collisions from independent pairs: high-order direct simulation Monte Carlo on GPUs*,
Pouyan Jahangiri. The manuscript is [paper/tex/main-2.pdf](paper/tex/main-2.pdf), with its supplement
in [paper/tex/supplement-2.pdf](paper/tex/supplement-2.pdf).

## License

[MIT](LICENSE)
