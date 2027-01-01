# The collision step on a graphics processor

This folder holds the experiment of step 12 of the build plan: the
collision step of H-DSMC against Bird's scheme and Nanbu's on a graphics
processor, from a million particles to a billion.

It stands apart from the crates. The crates take no dependency and are the
solver; this folder is an experiment on the collision step alone, in a gas
that does not move, and needs Python, a C compiler and, for the graphics
processor, CuPy.

A second experiment, of a whole flow with its flight and its walls, is in
the same folder and is described in the second half of this file. A third
part has the other gases and flows, a fourth a gas whose collisions
are followed along their path, and a fifth the rest of how
H-DSMC is computed for such a gas.

## What is in it

| File | What it holds |
| --- | --- |
| `kernels.h` | The work of one thread, as functions of one element: the random numbers, the random order of a cell, the collision, one pair of a round, Bird's pairs. Compiled twice, for the graphics processor and for the processor of a laptop. |
| `kernels_cuda.cu` | The kernels of the graphics processor: each calls one function of `kernels.h` for each thread. |
| `cpu_backend.c` | The same on a laptop, one element after another, for checking. |
| `layout.py` | The step of H-DSMC laid out ahead of its collisions: which places of the random order each round pairs. |
| `backends.py` | The two places the kernels run: `Gpu` (CuPy) and `Cpu` (ctypes). |
| `schemes.py` | The contestants. |
| `checks.py` | The checks that come before any timing. |
| `experiment.py` | The runs of the experiment and how one run is made. |
| `modal_app.py` | The experiment on the graphics processors of Modal. |
| `analysis.py` | The tables, from what the runs gave. |

## The contestants

| Name | What it is |
| --- | --- |
| `bird-cells` | Bird's scheme, one thread to a cell, the pairs of the cell one after another. |
| `bird-batches` | Bird's scheme, the pairs of all the cells in batches of pairs that share no particle. The same gas as `bird-cells`, to the last bit. |
| `nanbu` | Nanbu's scheme: one round, every particle in one pair at the most. |
| `nanbu-16`, `nanbu-160` | Nanbu's scheme in 16 and in 160 shorter steps. In 160, at the collision fraction 0.5, it is as near the Boltzmann equation as the third order in one step. |
| `hdsmc-2` to `hdsmc-5` | H-DSMC of the orders 2 to 5: one round after another, the pairs of a round at once. |

## How the pairs are picked with nothing to sort

A graphics processor makes the pairs of a round at once only if no two of
them hold the same particle, and the usual ways to see to that are to sort
or to lock. Here neither is needed.

The particles of a cell are put in a random order by a function of the
place: `order_of(x)` is the particle in the place `x`, a Feistel network
with keys of the cell and the step. A step is then written, before any
collision, as runs of places: the pair `j` of a run is the places
`from_a + j` and `from_b + j`. Which places a round takes is settled by
the scheme alone, since a particle joins the group of its round whether or
not its collision changes it.

Particles that have met in a step are kept apart by the layout: those that
have met, a family, are kept together, a round takes whole families out of
a group, and pairs the members of one family with those of another.

Bird's scheme cannot be laid out so, since its later pairs are to find
their particles as the earlier ones left them. Its batches are found on
the processor: every pair not yet made writes its number to its two
particles, a particle keeps the lowest, and the pairs that both their
particles kept are made. That is done until no pair is left.

There is more than one way to go about it, and which is the fastest
depends on the gas. Six are tried on every gas, and the fastest is timed:
the pairs still to make are sifted out after each batch or not; the first
four or eight batches are made without a look at what is left; and the
pairs that a batch makes are gathered before they are made, which pays
where a collision is costly, since the threads of the pairs that wait
would stand idle beside those that collide.

## Where this differs from the solver

The scheme is that of the article. How its draws are made differs from the
crates, so the two give the same gas in its statistics and not number for
number:

* The collisions of a round are made in whole numbers of families (twos in
  the second round, up to sixteens in the fifth), and what a round is owed
  is carried to the next step. The solver draws a whole number at random.
* Which two groups a collision takes from is not drawn for each collision:
  each kind of pair is given its share of the round.
* A group holds families of more than one kind, by the rounds that made
  them. What a round takes out of a group, it takes from each kind as the
  group holds of it. Taken off the front, the fourth and fifth orders were
  off by four parts in a hundred thousand, which the checks found.
* Every cell takes the same layout of a step, each with an order of its
  own. In cells of a hundred particles a round is then a pair or two off
  what it is to make in every cell at once, in one step, and right over the
  steps.
* The random numbers are Philox 4x32 with ten rounds, a function of a
  counter, so that a thread needs no state.

## To run it

On a laptop, the checks (two minutes at twenty million particles):

```bash
python3 gpu/checks.py 20000000
```

On Modal, the checks, and then the runs:

```bash
modal run gpu/modal_app.py --what checks --card L4
```

```bash
modal run gpu/modal_app.py --what runs --card H100 --blocks A,B,C,D --tag final
```

```bash
modal run gpu/modal_app.py --what runs --card B200 --blocks E --tag final
```

```bash
python3 gpu/analysis.py results/gpu/final-*.json
```

The 92 checks are made on the card before its runs, and no run is made if
one fails. The runs take 25 minutes of an H100 and one of a B200, which
was two dollars when they were made. A run that is stopped goes on from
where it was when the same command is given again.

## What it found

With a hundred million particles and more in one cell, a step of H-DSMC
takes a third of the time of Bird's scheme in batches: a billion
particles at the collision fraction 0.5 in 69 ms against 206 on an H100.
Nanbu's scheme takes the same time and is far less accurate; cut into the
160 steps that make it as accurate as the third order, it is 9% slower
with a billion particles and 39 times slower where a collision is costly
and a step holds a hundred thousand of them. In many cells H-DSMC is 1.4
to 2.0 times as fast as Bird's scheme at an equal step, and with a costly
collision and ten million of them a step nothing is ahead. The tables are
in `results/gpu/tables.txt`, and what they show and do not show is in the
build plan (Section 7, what step 12 shows).

# A whole flow on a graphics processor

The experiment above is of the collision step in a gas that does not
move. The second experiment of this folder, step 13 of the build plan, is
of a whole step of a flow: the flight of the particles, the ends of the
gap, the putting of the particles side by side cell by cell, and the
collisions of cells that hold what the flow gives them. The flows are
three of the solver's, between two planes: the sheared gas and the shear
wave of Test 5, and the wall set in motion of Test 10.

## What is in it

| File | What it holds |
| --- | --- |
| `flow_kernels.h` | The work of one thread in a flow: the flight of a particle and the ends of the gap, the plan of a cell (how many pairs each round makes of it, in whole numbers), the places of those pairs, Bird's pairs in a cell, the sums of the layers. Compiled twice, as `kernels.h` is. |
| `flow_cuda.cu` | The kernels of the graphics processor, and the counting that puts the particles side by side. |
| `flow_cpu.c` | The same on a laptop, for checking. |
| `flow_backends.py` | `FlowGpu` and `FlowCpu`: the backends of `backends.py` with what a flow adds. |
| `flow.py` | The flows, the contestants, and what is measured: the viscosity from the sheared gas and from the shear wave, the momentum that a sliding wall gives the gas, each beside what the solver's tests hold it against. |
| `flow_checks.py` | The checks of a flow, which come before any of its timings. |
| `settled_checks.py` | The checks of a cell that begins settled (below), which no run of the paper did. |
| `flow_experiment.py` | The runs of the experiment and how one run is made. |
| `flow_modal.py` | The experiment on the graphics processors of Modal. |
| `flow_analysis.py` | The tables, from what the runs gave. |

## How a step is made

The gas is so many copies of the flow side by side, each with its cells
along the gap. Two hundred cells of five million particles and twenty
million cells of fifty are then the same billion particles in the same
flow, and only the size of a cell differs. A particle stays in its copy.

A step is flight and then collisions, in turn, as the solver has it in
Tests 5 and 10:

1. **Flight.** Every particle flies for the time step. One that meets a
   wall is sent back from it with a velocity drawn at the temperature and
   the speed of the wall, and flies on for what is left of the step; a
   mirror turns it back; an open end brings it in at the other.
2. **Side by side.** The collisions need the particles of a cell next to
   one another. The thread that moves a particle also counts it for its
   cell; the counts added up say where each cell begins; and every
   particle is then written to the next free place of its cell, in a
   second copy of the gas, which becomes the gas. The 256 threads of a
   block count among themselves first and add to each cell once, so that
   a billion threads do not wait on the counts of a few cells.
3. **The plan of each cell.** A cell makes the collisions that the number
   of particles it holds asks of it: its collision fraction is that of the
   flow times (N - 1) over the mean of N, as in the solver. One thread for
   each cell turns Eq. (29) into whole numbers of pairs for each round,
   and carries what the cell is owed to its next step.
4. **Collisions.** For H-DSMC the places that a round pairs are a closed
   form of the plan (no layout is made ahead, as it is for the still gas),
   and the cell is put in a random order of its own, with nothing sorted.
   The pairs of a round are made in one of three ways. With one thread to
   a pair over all the cells at once, each cell with as many threads as
   the cell of the most pairs ("slots"), which suits large cells. The same
   with no thread left without a pair, each finding its cell among the
   pairs counted up ("packed"), which suits small cells and a costly
   collision, where an idle thread waits for those beside it. Or with one
   thread to a cell that makes all its rounds ("cells"). The three leave
   the same gas, to the last bit, and the fastest on each gas is the one
   that is timed. Bird's scheme is run in its two ways, as before: one
   thread to a cell, or all the pairs of all the cells in batches that
   share no particle, the batches made in the six ways of the first
   experiment with the fastest timed.

## Where the flow differs from the solver

* The solver draws the whole number of collisions of a cell at random;
  here what a cell is owed is carried from step to step, and held to four
  collisions at the most.
* The third order takes the collisions of its second round in whole
  families of two.
* On the graphics processor the particles of a cell end in no set order
  when they are put side by side, since the threads of a block write in
  the order they come. The collisions put the cell in a random order of
  their own, so the gas is the same in its statistics; but a run on the
  card is then known by its seed in its statistics and not number for
  number. On the laptop the order is set.
* The stress of the sheared gas is taken from the velocities of the
  particles (the mean of the sum of vx vy before the collisions of a step
  and after them) and not from what crosses the faces of the cells. The
  two are the same quantity.
* A contestant is run at a step only if the longest step of its cells is
  1.2 times that step or more, which is the solver's own rule. So the
  third order, whose longest step is 0.5, is run at 0.4 where the others
  are run at 0.5.

### Local step bounds

After flight and sorting, the flow solver checks every cell with at least
two particles before it schedules any pairs. The number of collision
substeps in a scheme name is a minimum. The solver increases it for the
whole domain until each local fraction per substep is at most
`2/(m+1)` for order `m` of H-DSMC, or 1 for Nanbu and the stage methods.
It uses the same cell volumes as the planner. With occupancy averaging,
the larger of the previous mean and current count bounds all intermediate
means. Particle positions, the transport interval and accumulated
residuals are preserved. Bird's method does not use this check.

`Flow.counted()` reports `max_substeps` and `steps_with_extra_substeps`
for round-based methods. When extra substeps occur, fixed-count analytical
predictions describe the nominal schedule only. The check adds a reduction
and synchronization on a GPU. It does not validate a gas's collision-rate
majorant or guarantee that all requested pairs are available.

Run `python3 gpu/test_flow_subcycling.py` for small deterministic checks.
The archived flow timings used fixed counts at revision `673adfda`.
They do not measure the cost of this check. Use revision `28a8dab` for
the original initialization study. The historical stress fixture in
`settled_checks.py` keeps its original one-part schedule for that test only.

## To run the flow

On a laptop, the checks (twenty seconds; with the shear wave, a minute):

```bash
python3 gpu/flow_checks.py 2000000 1000000
```

On Modal, the checks, and then the runs:

```bash
modal run gpu/flow_modal.py --what checks --card L4
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --tag flow-final
```

```bash
modal run gpu/flow_modal.py --what runs --card B200 --blocks F7 --tag flow-final
```

```bash
python3 gpu/flow_analysis.py results/gpu/flow-final-*.json
```

The 135 checks (the 92 of the still gas and 43 of the flow) are made on
the card before its runs, and no run is made if one fails. The 364 runs
take 70 minutes of H100 cards, shared out among 17 of them, and 4 of a
B200, which was five and a half dollars when they were made.

## A cell that begins settled

A cell carries from step to step the parts of pairs that it could not make
in whole numbers. In every run of the paper a cell begins owed a random
part of each thing that it makes. In a cell of fewer than about a hundred
particles that is not what the cell stands owed once it has made some
steps: the third round can pair no more of the groups 0 and 2 than four
for every family that the second round made, so those pairs wait, and the
cell stands owed more than half a pair of them. Such a cell makes too few
of them in its first step and makes them up in the few steps
after. Nothing is lost. The gas is behind by about 0.03 of a step from
then on, which a flow that is measured once it has settled does not see.

| Particles in a cell, and the step | Pairs of the groups 0 and 2 that a step is to make | Made in the first step, as the cells began | Made in the first step, settled |
| --- | --- | --- | --- |
| 20, at 0.3 | 0.1800 | 0.0406 | 0.1806 |
| 42, at 0.3 | 0.3780 | 0.1787 | 0.3772 |
| 50, at 0.4 | 1.0667 | 0.7116 | 1.0673 |
| 100, at 0.3 | 0.9000 | 0.8990 | 0.9004 |
| 500, at 0.3 | 4.5000 | 4.4999 | 4.4999 |

With the switch on, a cell makes its plan 64 times over, without its gas,
at the first step that it holds two particles or more, and is then owed
what it would be after as many steps (`settle_a_cell` in
`flow_kernels.h`). It costs nothing in the steps after. The switch is off
by default, as it was for the flow benchmarks. The initialization switch
does not disable the local step bound.

On a laptop, the checks of it (half a minute), and the checks of a flow
with every cell settled:

```bash
python3 gpu/settled_checks.py
```

```bash
HDSMC_SETTLED_START=1 python3 gpu/flow_checks.py 2000000 1000000
```

On Modal, `--settled` asks for it, for the checks and for the runs:

```bash
modal run gpu/flow_modal.py --what checks --card L4 --settled
```

The table is from `results/gpu/settled-checks-laptop.txt`, which is what
the first command printed: 200 000 cells of each size, on the laptop's
kernels. In a gas of two temperatures that flies, four million particles
in cells of 50 at the step 0.4, the third order leaves after five steps
0.37027 of the stress as its cells began and 0.36772 settled, which is
0.69 parts in a hundred less, with a scatter of 0.12 over eight seeds.
This is of Maxwell molecules on a laptop. It has not been run on a card,
and no flow has been measured with it.

## What the flow found

A whole step of H-DSMC of the third order is 1.3 to 1.5 times as fast as
the faster of Bird's two ways in cells of 500 particles and more, with a
billion particles at the collision fraction 0.3 on an H100: 75 to 86 ms
against 98 to 127. The collisions alone are twice as fast; flight and the
putting of the particles side by side, which every contestant shares, are
half of Bird's step and two thirds of H-DSMC's. There is no lead in cells
of 50 particles (1.02), a small one where the cells are as many as the
card has room for threads and Bird's scheme with a thread to a cell does
well (1.10 in 20 000 cells of 50 000), and none on the B200 in cells of
500 (0.95). With a costly collision the lead is 1.75 where a step holds
a hundred thousand collisions and nothing (1.03) where it holds ten
million.

In accuracy the third order and Bird's scheme are the same in a flow: at
every step from 0.1 to 0.4 the two give the shear wave the same viscosity
to within 0.03%, both off by what taking flight and collisions in turn
costs (0.4% at the step 0.4). Nanbu's scheme is as fast as H-DSMC and off
by 2.4 to 9.7%; in 16 shorter steps it is as near the theory as either
and takes 16 to 25% longer than the third order. The tables are in `results/gpu/flow-tables.txt`, and
what they show and do not show is in the build plan (Section 7, what step
13 shows).

# The other gases and the other flows on a graphics processor

The flows above are of Maxwell molecules between two planes. The third
part of this folder, step 14 of the build plan, has the gases and the
flows of the solver's tests that they left out, and one gas that the
solver does not have.

**The gases.** Maxwell molecules, hard spheres and variable hard spheres,
as the solver has them, and variable soft spheres (Koura and Matsumoto),
which neither the solver nor the article has. The rate of a pair goes as a
power of its relative speed, and every gas has a mean collision rate of
one for each molecule at the temperature one. A flow has one bound on the
rate of a pair for all its cells and all its steps, the rate at 8 thermal
speeds of the hottest gas that it is to hold; the pairs are counted for
that bound, and a pair collides if a uniform number times the bound is
under its own rate. A pair that is turned down keeps its velocities, and
in H-DSMC it joins its group all the same, as in the solver. A soft sphere
turns its relative velocity by an angle from where it points, with
cos χ = 2 u^(1/α) - 1; α = 1 is a hard sphere. Its viscosity is that of
the variable hard sphere times (α+1)(α+2)/(6α), which is exact for soft
Maxwell molecules and the first approximation for the others.

**The mixture.** Argon and helium as Maxwell molecules, with the masses
and the three rates of the solver's Tests 7, 12 and 13.

**The flows.**

| Flow | Solver's test | What is measured |
| --- | --- | --- |
| The sheared gas and the shear wave in each gas | 5 | the viscosity |
| A gas between a hot wall and a cold one | 6 | the heat conduction |
| A beam through a slab of gas | 8 | what is left of the beam at each depth |
| Argon adrift in helium, with no flight | 7 | the rate at which the drift dies |
| Argon and helium left to mix | 13 | the coefficient of diffusion |
| A gas between a turning cylinder and one at rest | 9 | the torque |
| The same between two mirrors, fast enough for rings of vortices | 11 | the strength of the rings, their growth, the critical speed |
| Argon and helium in a cylinder whose wall turns | 12 | the times of spin-up and of separation |

## What is in it

| File | What it holds |
| --- | --- |
| `gases.py` | The gases and the mixture: the rate of a pair, the bound, the viscosity and the heat conduction of the theory. |
| `mixtures.py` | What is measured of a mixture, and what a step is to give for the drift and for the diffusion. |
| `cylinders.py` | The flows between two cylinders, the equations of a viscous gas between them (for the start of a flow and for the torque that a step is to give), and what is measured. |
| `gas_checks.py`, `cylinder_checks.py` | The checks of the gases, of the mixture and of the cylinders. |
| `second_matrix.py` | The runs, and how one is made. |
| `second_analysis.py` | The tables. |

`kernels.h`, `flow_kernels.h`, `flow_cuda.cu`, `flow_cpu.c`,
`flow_backends.py` and `flow.py` hold the collision of a pair in any of
the gases, flight between two cylinders with ends that are mirrors or
turn round, the volume of a ring in the plan of its cell, a count of a
cell that is a mean over its steps, and the sums that the measures need.

## Where this differs from the solver

* For the mixture the pairs of every scheme are counted for one bound,
  the largest of the three rates, and a pair collides with its own rate
  over that. The solver's H-DSMC levels the rates of the kinds of pair
  instead (build plan, Section 3). The two give one gas.
* Variable soft spheres are not in the solver, and are held against the
  theory alone.
* The torque and the heat flux are taken from the velocities of the
  particles, as the stress is, and not from what crosses a wall or the
  faces of the cells.
* The first mode of the two gases left to mix takes the place of a
  particle in its cell to be the middle of the cell.
* In the third round of the third order, the particles of the group 2
  are taken evenly from the two that each pair of the second round left:
  the one that had collided before that pair, and the one that had not.
  The solver draws them at random, which does the same. (A first run took
  them from the one side alone; see what it found, below.)

## To run it

On a laptop, the checks (a minute; with `long`, twenty):

```bash
python3 gpu/gas_checks.py 1000000
```

```bash
python3 gpu/cylinder_checks.py 400000
```

On Modal, every check on a small card, and then the runs:

```bash
modal run gpu/flow_modal.py --what checks --card L4 --long-checks --tag second
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix second --blocks G,H,B,D,M,T,S --split "1e+09:4,1e+08:2" --tag second
```

```bash
modal run gpu/flow_modal.py --what runs --card B200 --matrix second --blocks R --kinds timing --tag second
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix second --blocks R --kinds vortices --split "1e+07:4" --tag second-after
```

```bash
python3 gpu/second_analysis.py results/gpu/second-H100-*.json results/gpu/second-B200-*.json results/gpu/second-after-*.json
```

The 197 checks (the 135 above, 53 of the gases and 9 of the cylinders)
are made on the card before its runs; with the long ones there are 206.
The runs took six and a half hours of H100 cards, shared out among ten,
and four minutes of a B200, which was twenty-nine dollars when they were
made; the vortices to their end are three hours of that.

## What it found

The flows on the card give the numbers of the solver's tests, with a
billion particles where the solver has a few hundred thousand. The heat
conduction of Maxwell molecules is 0.991 of the theory's for Bird's
scheme and for the third order (the solver: 0.991). What is left of the
beam at 2.25 free paths is 0.1146 and 0.1143 (the law: 0.1146). The drift
of argon through helium dies at 1.0016 and 1.0013 of the exact rate. The
coefficient of diffusion is 1.0010 and 1.0017 of the theory's. The torque
at the fastest of the four speeds is 0.9668 and 0.9678 of that of a slow
flow that sticks (the solver: 0.97). The mixture turns with its wall in
the time 68.2 and comes apart in 170.2 (the solver: 68.6 and 170.5), and
in the end the argon at the wall is 1.4695 of its mean against 1.4694 by
the law. In each the third order is with Bird's scheme to two parts in a
thousand or nearer, and Nanbu's scheme is off by 2 to 13 parts in a
hundred, and by a third in the beam.

In speed the lead of the third order is smaller in these flows than in
the sheared gas of Maxwell molecules. A whole step with a billion
particles, against the faster of Bird's two ways: 1.28 in the heated gas,
1.15 in the beam and in the two gases left to mix, 1.11 in the mixture
spun up, 1.04 between two cylinders in cells of 500. In hard spheres the
sheared gas has it at 0.98 in cells of 500, 1.12 in cells of 50 000 and
1.53 in cells of 5 million; in the variable spheres at 1.08 in cells of
500 and 1.13 to 1.17 in cells of 50 000; between two cylinders in cells
of 5 million, 1.45. A gas whose pairs can be turned down makes fewer collisions of the
pairs it counts, so the collisions are less of a step, and flight and the
putting side by side, which all share, are more. With no flight at all
(argon adrift in helium) the step is its collisions, and the third order
is 2.1 to 2.2 times as fast. In the cells of the vortices, of 42
particles, Bird's scheme with a thread to a cell is the fastest and the
third order has 0.72 of its speed.

The first run of the matrix had the third order off by a quarter of a
hundredth in every gas but evenly scattered Maxwell molecules: the third
round took its particles of the group 2 from one side of the pairs of the
second round. That was a fault of these kernels and not of the scheme. It
was mended, a check was added that fails on the old places, and the runs
of the third order were made again; the first ones are kept in the files
of the first run.

The vortices were taken to their end with 12 million particles, twenty
copies of the solver's gas. No copy has rings at the speed 1.5 and all
have one at 1.9 and above, with the strength of the solver's Test 11 to
its scatter (0.0263, 0.0310 and 0.0340 of the speed of the cylinder for
the third order, where the solver has 0.0264, 0.0311 and 0.0340), grown
at its rate, and a critical speed of 1.616 for Bird's scheme and 1.628
for the third order (the solver: 1.609 and 1.624; the equations: 1.628).
The torque there reads 1 to 1.6% under the solver's for every contestant,
which is likely of the measure: a sum over the velocities of the
particles leaves out what a collision carries across a cell. The tables
are in
`results/gpu/second-tables.txt`, and what they show and do not show is in
the build plan (Section 7, what step 14 shows).

# A collision that is costly in earnest

The first part of this folder made a collision costly by turning its
relative velocity in ten thousand small turns, the same for every pair.
The fourth part, step 15 of the build plan, has a gas whose collisions
cost what a collision costs: each is followed along its path.

**The gas.** Atoms of argon at about 300 kelvin, which pull and push each
other by the force of Lennard-Jones, 4(r^-12 - r^-6) in the depth of its
well and the width of the atom, with the temperature 2.5 times the well.
The force is cut at 2.5 widths and the energy shifted to end there at
nought, so that two atoms that pass farther apart than that do not turn
at all, and the cut is the gas and not an error of it. The pairs are
counted as those of hard spheres 2.5 widths across: one bound on the rate
for all the cells and all the steps, the relative speed of 8 thermal
speeds, and a pair collides if a uniform number times the bound is under
its own relative speed. About 28 pairs in a hundred do. A pair that
collides is given how far apart the two atoms would pass, 2.5 widths
times the root of a uniform number, and its path is followed from where
the force begins to where it ends. The relative velocity is turned by the
angle the path turned.

**The path.** Two atoms in the plane of their meeting are one particle of
half the mass, and it is moved by the velocity Verlet scheme. Two paces
are built: steps of one length of time, 0.01 widths at the fastest the
pair can be, and steps of one length of way, 0.01 widths each, with the
speed along the line between the atoms set after each step to what the
energy leaves. By time a path has 378 steps in the mean and 4644 at the
most, and its angle is off by a ten-thousandth at the worst; by way it
has 341 and 1484, and is off by eight ten-thousandths.

**What the theory says.** The angle of a pair by quadrature, with the
turning point taken out; the integrals over it that the viscosity and the
heat conduction of a gas need; and from them the two in the second
approximation of Chapman and Enskog. The collision integral agrees with
the table of Hirschfelder, Curtiss and Bird at five temperatures to four
parts in ten thousand when the force is cut at six widths. Cut at 2.5 it
is 1.0902 at this temperature, where the table has 1.093.

**Only the pairs that collide are given to the costly threads.** Whether
a pair collides is settled by its own random numbers, so it can be asked
ahead: the pairs of a round, or of a batch, are asked, those that collide
are put side by side, and a thread is started for each of them alone. It
is built for the rounds of H-DSMC and for Bird's batches alike, and it
leaves the gas of every other way bit for bit. A contestant is timed in
each of its ways and the fastest is kept.

## What is in it

| File | What it holds |
| --- | --- |
| `path_theory.py` | The angle of a pair, the integrals of the gas, its collision integral. |
| `path_checks.py` | The checks of the theory, of the paths, of the collisions and of what a flow keeps. |
| `path_matrix.py` | The runs. |
| `path_analysis.py` | The tables. |

`kernels.h` holds the path of a pair and the test of a pair apart from
its collision; `flow_kernels.h`, `flow_cuda.cu`, `flow_cpu.c`,
`flow_backends.py` and `flow.py` hold the asking ahead for the rounds and
for the batches; `gases.py` holds the gas.

## To run it

On a laptop, the checks (two minutes):

```bash
python3 gpu/path_checks.py 400000
```

On Modal, the timings and then the shear waves:

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix path --blocks P1,P2,P3,P4 --split "1e+06:2,1e+07:3" --tag path
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix path --blocks P5 --wave 50000000 --split "5e+07:4" --tag path-wave
```

```bash
python3 gpu/path_analysis.py results/gpu/path-H100-*.json results/gpu/path-wave-H100-*.json
```

The 62 checks (39 of the flow and 23 of this gas) are made on the card
before its runs.
The timings took 16 minutes of H100 cards, shared out among seven, and
the shear waves 44 minutes of four; with a rehearsal on L4 cards that was
six dollars when they were made.

## What it found

The gas has the viscosity of its theory. The shear wave with 50 million
particles at the step 0.3 gives 1.0027 of it for Bird's scheme and 1.0026
for the third order (errors of 0.0007 and 0.0002), the third of a
hundredth over that the other gases of this folder give in that wave. The
second order has 1.0035, and Nanbu's scheme 0.9969, which is under Bird's
by what its step says. The two paces give one viscosity.

At an equal step the third order is ahead, by less than where every
collision cost the same. A whole step at 0.3 in cells of 500, against the
faster of Bird's two ways: 1.19 with a hundred thousand particles, 1.33
with a million, 1.87 with ten million, 1.21 with a hundred million. In
cells of 50 it is 1.06 to 1.24, in cells of 5000 and of 50 000, 1.4 to
1.6. The second order has 1.25 to 2.06 and Nanbu's scheme 1.2 to 2.8.
With the paths in strides a quarter as long, so that a collision costs
four times as much, the third order has 1.3 to 1.7: a costlier collision
does not widen the lead, since the collisions are three quarters to nine
tenths of the step already. The first part of this folder had 3 for a costly collision that
cost every pair the same, and the second part 1.75.

Two things take the lead away. A round is over when its slowest path is,
and a path can be twelve times as long as the mean; Bird's late batches
are small and seldom hold such a path. And the pairs that collide can be
sorted out ahead for Bird's batches as well as for the rounds, which
helps the batches as much.

At equal accuracy the third order is level with Bird's scheme. The pairs
of this gas are counted for a sphere 2.5 widths across at 8 thermal
speeds, twenty pairs for each collision that a hard sphere of the same
viscosity would make, and the longest step of an order is counted in
those pairs: the third order's is a sixty-seventh of the time in which
the gas loses its stress. Bird's scheme has no longest step. At a step
eight times as long (2.4) its viscosity is 1.0027, as at 0.3; at sixteen
times, 1.0045, and at thirty-two, 1.0141, which is what its step says.
The shear wave of 50 million particles to its end took Bird's scheme 161
seconds at the step 0.3 and 111 and 117 at 1.2 and 2.4; the third order
115 at 0.3 and 99 at its longest step; the second order 86 at its
longest, with a viscosity of 1.0016. So with each at its best step the
third order is 1.12 times as fast as Bird's scheme and the second order
1.29 times. The timings of ten million particles say the same: for a unit
of the time of the gas the third order at its longest step has 0.94 to
1.19 of the speed of Bird's scheme at the best of its steps, and the
second order 1.4 to 1.5.

Paths in steps of one length of way did not pay. The longest path is a
third as long, but a step of it costs more, and a whole step of the gas
took 1.8 to 2.7 times as long as with steps of one length of time, for
every contestant.

The tables are in `results/gpu/path-tables.txt`, and what they show and
do not show is in the build plan (Section 7, what step 15 shows).

# A step in parts, and rounds that do not wait

The fourth part left the third order level with Bird's scheme at equal
accuracy, for two reasons: its longest step is short in the time of this
gas, and a round waits for its slowest path. The fifth part, step 16 of
the build plan, completes the way H-DSMC is computed with an answer to
each. Bird's scheme is run as in the fourth part, with one thread to a
cell and in batches made one after another.

**A step in parts.** A scheme named `hdsmc-3-6` makes a step of the flow
as six collision steps of the third order, each a sixth as long, and the
particles fly and are put side by side once for all six. `hdsmc-2-5` and
`nanbu-3` are the second order in five parts and Nanbu's scheme in three.
With a step of the flow of 2.4 each part is within the longest step of
its order. The parts are steps of H-DSMC as the article has them.

**Rounds that do not wait.** A round gives each path a budget of steps.
A pair whose path is not at its end by then is carried: it is written
down with how far it came, and gone on with beside the pairs of the
rounds that follow, each time for the budget again. The gas is to be the
one that the rounds leave when each waits. So a particle of a carried
pair is in no later pair until the carried one is made: a later pair
that holds such a particle is kept back, and carried too. Two numbers for
each particle keep the order: the turns that carried pairs have asked of
it, and the turns served. A carried pair takes the next turn of each of
its particles and is made when both have served all the turns before its
own. The carried pairs go from part to part, and all are made before the
particles fly.

The carried pairs are kept in two lists. A round goes on with those of
one and writes into the other those that it carries on and the new ones,
so that the pairs still carried lie side by side. The pairs that pass the
test are counted up on the card, and the processor asks the card for its
counts once a round.

**One compiled copy of the collision.** A pair that was gone on with by
another kernel than the one that began it came out with other last
digits on the card, and not on a laptop: the card's compiler joins a
product and a sum into one rounding where it sees fit, and not alike in
every place that a function is written into. The collision of this gas
is compiled once (`followed_for_a_while` in `kernels.h`) and called from
every kernel, of Bird's scheme too. On L4 cards that cost every
contestant 7 to 12 hundredths of its speed.

`kernels.h` holds the path that can be left and gone on with;
`flow_kernels.h`, `flow_cuda.cu`, `flow_cpu.c` and `flow_backends.py`
the carried pairs; `flow.py` the schemes in parts and the ways of a
round, `unwaited 0.6` to `unwaited 1.2` for budgets of 300 to 600 steps;
`path_matrix.py` the blocks P6 and P7.

## To run it

The checks on a laptop are those of the fourth part, 32 now. On Modal,
the timings and the shear waves, each size on one card:

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix path --blocks P6 --tag path-lean
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix path --blocks P7 --wave 50000000 --tag path-lean
```

The 71 checks (39 of the flow and 32 of this gas) are made on the card
before its runs. The timings took 9 minutes of H100 cards and the shear
waves 18; with the first build, its runs and the rehearsals on L4 cards,
step 16 was five and a half dollars when it was made.

## What it found

With its step in parts and no round waiting, the third order is 1.7
times as fast as Bird's scheme in batches with a million and with ten
million particles in cells of 500, and 1.4 times with a hundred million;
1.65 in cells of 50 and 1.93 in cells of 50 000. The second order has
2.3, 1.9 and 1.4, and Nanbu's scheme 3.9, 2.2 and 1.4. That is for a unit
of the time of the gas, against Bird's scheme at the best of the steps
1.2, 2.4 and 4.8 on the same card. Against Bird's scheme with one thread
to a cell the third order is 12, 4.8 and 2.2 times as fast, and 1.8 in
cells of 50.

The viscosity is that of Bird's scheme. The shear wave of 50 million
particles at the step 2.4, in two runs of each: Bird's scheme 1.0031 and
1.0023 of the theory's, the third order in six parts 1.0016 and 1.0020,
the second order in five parts 1.0033 and 1.0019. Nanbu's scheme in three
parts has 0.9895 and 0.9886, a hundredth under, as its step says. On one
card the wave took Bird's scheme 133 seconds to its end, the third order
77 and the second order 74.

Of the two, the parts give the third order 1.2 with ten million
particles and not waiting the rest. Not waiting makes a step of the third
order 1.4 to 1.5 times as fast up to ten million particles and 1.09 with
a hundred million, where the card is full and a step is bound by the
work in all (means of five rounds on five cards; the first round alone
had 1.5 to 1.6 and 1.07); it gives the second order 1.2 to 1.3 and
Nanbu's scheme next to nothing, since a lower order has fewer rounds and more pairs in
each.

As first built, the rounds that do not wait were no faster on the H100:
the processor asked the card three times a round, and the carried pairs
lay scattered among those made already. The two lists and the counting
on the card are what made them pay.

The tables are in `results/gpu/path-parts-tables.txt`, and what they show
and do not show is in the build plan (Section 7, what step 16 shows).

# Molecules that turn

The fourth and fifth parts follow the path of two atoms of argon. The
sixth part has the collision that argon stood in for: two molecules that
turn as they pass, of nitrogen and of carbon dioxide. The constants of
both forces are in, from the supplements of their papers, with the
viscosity that each paper calculated for its force, which the unit of
time of the gas is taken from.

**The molecule.** A stiff rod: its atoms keep their distances, so it has
a place, a direction and a turning, and it does not shake. A rod has a
few sites on its axis, five for nitrogen and seven for carbon dioxide,
and every site of one rod acts on every site of the other. Two sites at
the distance R have the energy

    A exp(-alpha R) - f6(b R) C6 / R^6 - f8(b R) C8 / R^8 + q q' / R,

where f_n(x) = 1 - exp(-x) (1 + x + ... + x^n / n!) takes the far pull
away where the two are near. That is the form in which Hellmann fitted
the force that quantum mechanics gives (nitrogen: Mol. Phys. 111 (2013)
387, doi:10.1080/00268976.2012.726379; carbon dioxide: Chem. Phys. Lett.
613 (2014) 133, doi:10.1016/j.cplett.2014.08.057). The papers print the
form and the deepest place of the well, and the constants are in their
supplements. Those of nitrogen are in `molecule_force.py`, the version B,
which its paper adjusted and calculated its viscosity with. Typed in,
they give all 408 energies that the supplement prints for the fitted
force to half of the last digit printed, and the deepest place of the
well as the paper has it (3.9954 angstrom, 50.13 degrees, 157.14
kelvin). Those of carbon dioxide are in too, its version B, which its
paper improved by the measured second virial coefficient and tabulates
the viscosity of. They were read by a program out of the Fortran routine
of the supplement (`CO2_CO2_pot.f90`), and are the same digit for digit
(a digit off in one of them, or two kinds of pair taken for each other,
is caught). They give the one energy that the routine says it prints,
-723.480 kelvin at 3.533 angstrom and 58.60 degrees, as -723.48006, and
each of the 56 constants a ten-thousandth off moves it by more than its
last digit; the deepest place of the well is as the paper has it (3.533
angstrom, 58.60 degrees, 723.5 kelvin). The text file of the supplement
prints the same constants, and they give all 1229 energies that it
prints for the fitted force to half of the last digit printed (held
against its column of the version A they are off by 609 kelvin). Its
viscosity at 173 temperatures, 150 to 2000 kelvin, is in line for line.
`a_made_up_rotor()` has every kind of term with numbers that
were made up: it is for the machinery, and it is no gas of nature.

**A particle** has six numbers in this build and three in every other:
its velocity, and its turning, a vector at right angles to its axis
whose half square is the energy of its turning. Where the axis points is
drawn anew at each collision, in the plane that the turning leaves it.
The kernels are compiled a second time for it (`HDSMC_MOLECULES`), so
the kernels of every other gas are the text they were.

**The path.** Half a push, a flight in which each axis is turned about
its turning exactly, half a push; the force is worked out once a step.
Between 0.8 of the reach and the reach the energy is faded to nothing, so
that the force ends there and the cut is the gas and not an error of it.
A path can be left after any step and gone on with, and then ends with
the same bits, so the rounds that do not wait carry these pairs as they
carry those of argon. At its end the velocity and the two turnings are
stretched to the energy that the pair came with.

**The count of pairs.** As for argon: hard spheres as wide as the reach,
one bound for all cells, and a pair collides if a uniform number times
the bound is under its own relative speed. The unit of time is taken
from the viscosity that the paper of the force calculated at the
temperature of the gas. Past the end of that table it is taken from the
table carried on, and the gas says so in its name.

**The flows.** A flow starts with its turning at the temperature of its
flight. A wall gives a molecule a turning of its own temperature, and a
mirror leaves it. The shock wave takes the ends of a gas whose heats are
in the ratio 7 to 5, and its profile has the temperature of the turning
beside that of the flight.

| File | What it holds |
| --- | --- |
| `molecule_force.py` | The force of two rods written out in Python, the made-up rod, and the constants of nitrogen and carbon dioxide. |
| `molecule_checks.py` | The checks: the force, the paths, the collisions, the start, the walls, what a flow keeps, and that every way of making a step leaves the same gas. |
| `molecule_matrix.py` | The runs, in ten blocks: M1 to M6 and M9 to M12. |
| `molecule_curves.py` | The runs of M4 held against each other without a fit, from their kept looks. |
| `molecule_status.py` | How many runs of each block are done, counted from the files of the results, for the status page. |

`kernels.h` holds the force and the path of two rods; `flow_kernels.h`,
`flow_cuda.cu`, `flow_cpu.c` and `flow_backends.py` the turning of a
particle in a flow; `gases.py` the gas; `shock.py` and `flow.py` the wave
of a gas that turns.

## To run it

On a laptop the checks find mistakes in the machinery and give no number
for a paper. They need a Python with numpy (ten minutes):

```bash
python3 gpu/molecule_checks.py 20000
```

The matrix as a list, with a rough count of its work; with the seconds
that a step of a path of nitrogen takes it gives the dollars:

```bash
python3 gpu/molecule_matrix.py 1e-9
```

On Modal. The first two blocks, which measure what a step of a path
costs on the card, and then a block of flows, with a tag of its own so
that its files do not write over those of another block of the same
size:

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --blocks M1,M2 --particles-of-the-checks 400000 --tag molecules
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --blocks M4 --split "1e+06:2" --particles-of-the-checks 400000 --tag molecules-M4
```

Every call makes the checks of argon's paths and those of the molecules
on its card before its runs, and makes no run if one fails: 104 checks,
which take the card ten minutes, so 70 cents a job. A job is cut after 90
minutes, and a run that is cut is lost, so a job starts no run after its
first 60; the call made again takes up after the last run that ended.
(Until 20 December 2026 the cut was at 55 minutes and the last start at
45, and the first runs below were made under those.) One call can be
given a later cut, with the last start half an hour before it:

```bash
HDSMC_JOB_MINUTES=150 modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --blocks M4 --ids M4-124,M4-125,M4-126 --particles-of-the-checks 400000 --tag molecules-CO2-M4-300K
```

That is how M3 and M4 of carbon dioxide are run, a call for each
temperature of each block, so that Bird's scheme and the two orders of
H-DSMC are made on one card and their seconds can be held against each
other. The runs of carbon dioxide are named by their numbers in the whole
matrix (`--ids`); `--gases-of-the-runs` alone would number them afresh. `--long-checks` adds a turning that starts
cold and a shock wave of rods. Those two have not ended on a card: the
first job, which had them, was stopped by hand after 24 minutes.

Runs that a call did not get to are named by their numbers, and the
checks are made before them as before. With `--split` they are dealt out
in turn, so that of the three at 3000 kelvin Bird's scheme and the order
3 share one card, as they do at 300 and at 1000 kelvin:

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --blocks M3 --ids M3-010,M3-013,M3-014 --particles-of-the-checks 400000 --tag molecules-M3-tenth
```

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --blocks M4 --ids M4-021,M4-022,M4-023 --split "1e+06:2" --particles-of-the-checks 400000 --tag molecules-M4-3000K
```

Where the matrix stands, block by block, is counted from the files of
the results and written for its status page (`results/molecule-matrix`:
the page, the count, and `notes.json` with the runs that are on a card
at the moment):

```bash
python3 gpu/molecule_status.py
```

A rehearsal of the machinery on a card, with the made-up molecule in the
place of the two gases and every gas a thousand times smaller. Its
numbers are of no gas of nature:

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix molecules --gases-of-the-runs made-up-rotors --blocks M1,M2,M3,M4 --fewer 1000 --tag molecules-rehearsal
```

## The matrix

83 runs on H100 cards, 53 of nitrogen and 30 of carbon dioxide.

| Block | What it asks | Runs |
| --- | --- | --- |
| M1 | One collision: what a path keeps, how long it is, what a step of it costs, at 300 and 6000 kelvin and two strides | 8 |
| M2 | How the lengths of the paths are spread, at three temperatures | 6 |
| M3 | A gas at rest stays at rest, the flight and the turning at one temperature, with a million molecules | 12 |
| M4 | A turning that starts cold: how fast it catches up with the flight | 18 |
| M5 | The viscosity by a shear wave, against the one that the paper of the force calculated, at 300 and 1000 kelvin with Bird and the order 3 | 8 |
| M6 | The shock wave in nitrogen at Mach 2.0 and 6.1, a million molecules, Bird and the order 3, against the measured waves | 4 |
| M9 | The speed in cells of 500: nitrogen with 1 and 10 million molecules, carbon dioxide with 10 million; Bird at three steps and the order 3, once | 12 |
| M10 | The speed in cells of 50 and of 50 000, 10 million molecules of nitrogen, once | 8 |
| M11 | What the step in parts and the rounds that do not wait bring alone, 10 million molecules of nitrogen, order 3, once | 3 |
| M12 | The speed at 6000 kelvin, 10 million molecules of nitrogen, once | 4 |

The contestants are Bird's scheme in batches and the orders 2 and 3 of
H-DSMC. Nanbu's scheme is not run. Bird's scheme with one thread to a
cell is not run either, by the author's word of 20 December 2026 (46
runs fewer than the 520 before): it did not end a run of a million
molecules in 45 minutes, and Bird's scheme in batches leaves the same
gas bit for bit, which the checks show on the card with one thread to a
cell as the gas that the others are held against. So H-DSMC is held
against the faster of the two.

Still open: the temperatures and the source for how fast the turning
catches up (the version of the force of carbon dioxide is B,
as that of nitrogen is). The reach of 12 angstrom, the
fading from 0.8 of it and the stride of 0.03 angstrom are first choices;
M1 has settled nothing about the reach, and a run with each of them
halved is still to be made.

The first runs (below) left two more. The matrix as it stands cannot be
run at once. M7 (Mach 8 in nitrogen, for the pictures) and M8 (the shock
wave in carbon dioxide) were dropped by the author for their cost, and M6
was cut from 54 runs of 20 million molecules, 9 to 99 hours of a card
each, to four of a million, with a wave that travels 30 mean free paths
and not 45. In a cheap model gas with a quarter of a million particles
the shorter way leaves the wave as thick (0.2670 in the middle of 25
seeds against 0.2677 of 19 at Mach 6.1, and 0.2324 of 34 against 0.2371
of 20 at Mach 2.0, where one seed scatters by 0.005 and 0.015), for two
thirds of the steps. A job is cut after 90 minutes, so they need a later
cut (`HDSMC_JOB_MINUTES`). The runs left out keep their numbers. Both
Mach numbers are in Figure 9 of Alsmeyer (1976, read in full), who
measured nine of them in nitrogen from 1.53 to 10 in a shock tube, the
mean free path over the thickness to about 4 in a hundred. As it was first sized the whole matrix would
cost several times the 800 to 2600
dollars that were counted before a card had followed a path. And
at 1000 and at 3000 kelvin the turning has not caught up by the time 20
at which M4
ends, so the hotter gases of M4 need a longer run.

## What it found

All of it is of 20 December 2026, on H100 cards, and from single runs
with one seed: a first look, and no number of it is one for a paper yet.
It is of nitrogen, but for the paragraphs on carbon dioxide.
The files are `results/gpu/molecules-*.json`.

**The checks.** All 104 pass on the card in each of seven jobs: the 48 of
argon's paths and the 56 of the molecules, which are made with the
made-up rod and with nitrogen, with every scheme leaving the same gas
bit for bit in each of its ways. The
large cells of that last check are of 1000 and 300 molecules, where
those of argon are of 3000: the gas that the others are held against is
made with one thread to a cell, and with 3000 it took the card twelve
minutes.

**M1, one collision** (a million pairs each). No path is cut off.

| Kelvin | Stride, angstrom | Steps of a path, mean and longest | Energy off, mean and worst | Seconds for a step of a path |
| --- | --- | --- | --- | --- |
| 300 | 0.03 | 922 and 31 327 | 4.3e-11 and 2.0e-09 | 2.26e-09 |
| 300 | 0.015 | 1844 and 81 494 | 5.3e-12 and 2.7e-10 | 2.56e-09 |
| 6000 | 0.03 | 847 and 30 449 | 2.8e-12 and 4.0e-10 | 1.98e-09 |
| 6000 | 0.015 | 1693 and 60 898 | 3.5e-13 and 4.5e-11 | 1.96e-09 |

Half the stride leaves an eighth of the error of the energy. The turning
of the pair as a whole is kept to 2e-13 at the worst. Followed backwards
from its end, a path at 6000 kelvin comes home (off by 1.3e-08 at the
worst). At 300 kelvin the middle path is off by 2.6e-14 and one in a
hundred by more than 3.7e-12, but one in ten thousand by more than 0.017
of what it started with and the worst by more than all of it, and half
the stride does not change that (0.017 again). So fewer than one path in a hundred
and more than one in ten thousand does not come home at 300 kelvin. These
are read as pairs that go round each other for long, where the last
digit of a number grows along the path; that reading was not tested.

One thread of the card alone takes 1.52e-05 seconds for a step of a path
(64 paths with the card to themselves), which is 6700 times the 2.26e-09
of a full card. A launch ends when its longest path does, so a launch
with a path of 30 000 steps takes half a second however few pairs it
has.

**M2, the lengths** (400 000 pairs each). A straight path has 800 steps.
The mean is 924 steps at 300 kelvin, 865 at 1000 and 848 at 6000; one
path in a hundred has more than 2870, 2510 and 2444; one in ten thousand
more than 11 559, 10 421 and 8737; the longest 28 731, 42 435 and
28 972. At 300 kelvin the paths of more than 2000 steps are 3.3 in a
hundred and take a tenth of all steps. Among the first 6000 paths drawn,
the mean path is 0.36 of the longest of 32 in a row (0.36 and 0.37 at the
other two temperatures): if the 32 threads that a card works together
wait for the longest of their paths, a third of their steps are of paths
still going. That the card groups them so was not looked at.

**M4, a turning that starts cold** (a million molecules in cells of 500,
to the time 20, which is 310 steps at 300 kelvin, 394 at 1000 and 473 at
3000).

| Kelvin | Contestant | The turning nears the flight in | Seconds of card to the end | Seconds a step |
| --- | --- | --- | --- | --- |
| 300 | Bird in batches | 3.225 | 1219.2 | 3.93 |
| 300 | H-DSMC, order 2 in 5 parts | 3.219 | 480.8 | 1.55 |
| 300 | H-DSMC, order 3 in 6 parts | 3.210 | 439.7 | 1.42 |
| 1000 | Bird in batches | 5.535 | 1277.3 | 3.24 |
| 1000 | H-DSMC, order 2 in 5 parts | 5.538 | 511.5 | 1.30 |
| 1000 | H-DSMC, order 3 in 6 parts | 5.528 | 479.3 | 1.22 |
| 3000 | Bird in batches | 7.408 | 1249.6 | 2.64 |
| 3000 | H-DSMC, order 2 in 5 parts | 7.388 | 486.2 | 1.03 |
| 3000 | H-DSMC, order 3 in 6 parts | 7.318 | 522.2 | 1.10 |

The times are in mean times between collisions, as the viscosity of the
paper of the force gives them. At 300 kelvin the gas ends with its flight
and its turning at 0.6006 and 0.6000 (Bird), 0.6005 and 0.6001, 0.6008
and 0.5998, where three fifths of the start is 0.6004 and a scatter is
0.0013. At 1000 kelvin it ends at 0.604 and 0.595 with all three, and at
3000 kelvin at 0.610 and 0.586: not yet at one temperature, so the time
there is that of a fit to a turning still on its way, and a longer run
is needed to show its end. The three contestants give the time within 5
in a thousand of each other at 300 kelvin, 2 in a thousand at 1000, and
12 in a thousand at 3000 (7.408 with Bird, 7.318 with the order 3); with
one seed each, whether the last is a difference or scatter is not known.
The curves themselves are closer than their fits: read without one (when
the difference of the two temperatures has first fallen to 1/e of what it
was, `molecule_curves.py`), the orders of H-DSMC are within 0.3% of Bird
at all three temperatures, 0.17% for the order 3 at 3000 kelvin. The fit
goes down to a tenth of the difference, where its logarithm is noisy.
This reading was chosen after the runs were seen.
The runs at 3000 kelvin were made after the cut of a job was moved to 90
minutes. Each H-DSMC run took
its rounds without waiting (a budget of 640 to 959 steps of a path a
round, the rest carried), and Bird's batches wait for their slowest path.
At each temperature Bird and the order 3 ran on one card, where the order
3 took 2.8 times less (300 kelvin), 2.7 times less (1000) and 2.4 times
less (3000); the order 2
ran on the other card, and one card is not as fast as another. The
timings for a paper are those of M9 to M12, made once each.
No source for how fast the turning of nitrogen catches up has been read,
so these times are held against nothing yet.

**M3, a gas at rest**, with a million molecules. It was sized at ten
million, where a run does not fit a job; a million is its size now, by
the author's word of 20 December 2026, and the first files of it have
"tenth" in their names.

| Kelvin | Contestant | Flight | Turning | Fourth of the flight (5/3) | Second of the turning (2) | Seconds of card |
| --- | --- | --- | --- | --- | --- | --- |
| 300 | Bird in batches | 1.00021 | 1.00044 | 1.6679 | 2.0003 | 1110.5 |
| 300 | H-DSMC, order 2 in 5 parts | 1.00081 | 0.99953 | 1.6672 | 2.0015 | 473.6 |
| 300 | H-DSMC, order 3 in 6 parts | 1.00042 | 1.00012 | 1.6670 | 1.9987 | 455.9 |
| 1000 | Bird in batches | 1.00065 | 0.99978 | 1.6662 | 1.9975 | 1418.4 |
| 1000 | H-DSMC, order 2 in 5 parts | 1.00038 | 1.00018 | 1.6670 | 2.0012 | 691.3 |
| 1000 | H-DSMC, order 3 in 6 parts | 1.00068 | 0.99973 | 1.6689 | 1.9963 | 534.3 |

A scatter is 0.0013, and in all six runs the flight and the turning are
within one scatter of each other (the widest apart by 0.0013, the order
2 at 300 kelvin). The six ran on three cards, so their seconds are not to
be held against each other. Bird's scheme with one thread to a cell did
not end either of its runs in 45 minutes, and the limit cut both jobs
that held them; it is not run any more.

**Carbon dioxide, M1 and M2** (two jobs; 132 checks in each, where they
were 104 before the gas of carbon dioxide could be made, and none failed;
they took 1381 and 1390 seconds).

| Kelvin | Stride, angstrom | Steps of a path, mean and longest | Energy off, middle and mean | Paths cut off | Seconds for a step of a path |
| --- | --- | --- | --- | --- | --- |
| 300 | 0.03 | 1178 and 51 200 | 2.3e-11 and 4.6e-05 | 8 | 6.00e-09 |
| 300 | 0.015 | 2355 and 102 400 | 2.9e-12 and 5.7e-05 | 8 | 5.68e-09 |
| 6000 | 0.03 | 856 and 44 550 | 2.3e-12 and 1.0e-11 | 0 | 4.94e-09 |
| 6000 | 0.015 | 1712 and 89 099 | 2.9e-13 and 1.3e-12 | 0 | 4.26e-09 |

At 300 kelvin 8 paths of a million are cut off, at either stride: they
have taken 64 times the steps of a straight path (51 200 and 102 400,
the longest in the table) and the pair is still within the reach.
Nitrogen has none in a million. The well of carbon dioxide is 723 kelvin
deep, 2.4 times the temperature, where that of nitrogen is 157, half of
it; so these are read as pairs caught going round each other, and that
reading was not tested. Such a pair is let go as it is. In a flow its
energy is then set to what it came in with (`molecules_for_a_while`), so
the gas keeps its energy, and the rule is the same for every scheme. In
this block the energy is taken as the path left it: that is why the mean
is off by 4.6e-05 and the worst path by 9.6 times what it came in with,
while the middle path is off by 2.3e-11 and one in ten thousand by more
than 1.8e-09. At 6000 kelvin the worst is off by 1.4e-09. Half the
stride leaves an eighth of the middle error. The turning of the pair as
a whole is kept to 7e-13 at the worst. Followed backwards, one path in a
hundred at 300 kelvin is off by more than 1.3e-09 and one in ten
thousand by more than 1.6 times what it started with, at either stride
(nitrogen: 0.017); at 6000 kelvin the worst is off by 0.077, and by
4.8e-04 at half the stride. A step of a path takes 2.7 times as long as
nitrogen's (6.00e-09 against 2.26e-09 seconds, with 49 pairs of sites
against 25), and one thread alone 3.08e-05 seconds.

The lengths (M2, 400 000 pairs each): the mean is 1180 steps at 300
kelvin, 941 at 1000 and 858 at 6000, where nitrogen has 924, 865 and
848; one path in a hundred has more than 3949, 2785 and 2447; one in ten
thousand more than 19 266, 8391 and 9344; the longest 51 200 (cut off),
21 967 and 25 744. By these a collision at 300 kelvin costs the card 3.4
times nitrogen's (1178 steps of 6.00e-09 seconds against 922 of
2.26e-09), and the gas has 7.0 meetings in its unit of time where
nitrogen has 10.5: a run to the time 20 is then expected to cost about
2.3 times nitrogen's. That was an estimate; M3 and M4 have measured it
(below).

**Carbon dioxide, M3 and M4** (a million molecules in cells of 500, to
the time 20, which is 207 steps at 300 kelvin, 312 at 1000 and 354 at
2000). Five jobs, one for each temperature of each block, under a job
limit of 150 minutes, so that Bird and the two orders are made on one
card; 132 checks in each, none failed. The last run of M4 at 300 kelvin
(the order 3) was not begun, since its card was past its last start: it
was made on a card of its own, in a sixth job. That card took 1410
seconds for the checks and the card of its Bird 1396, so the two are
about as fast, but its 2.93 below is not of one card as the others are.

M3, a gas at rest:

| Kelvin | Contestant | Flight | Turning | Fourth of the flight (5/3) | Second of the turning (2) | Seconds of card | Bird's over it |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 300 | Bird in batches | 1.00006 | 1.00066 | 1.6660 | 2.0011 | 3317.6 | |
| 300 | H-DSMC, order 2 in 5 parts | 1.00045 | 1.00007 | 1.6665 | 2.0000 | 1145.6 | 2.90 |
| 300 | H-DSMC, order 3 in 6 parts | 1.00081 | 0.99954 | 1.6651 | 2.0031 | 910.7 | 3.64 |
| 1000 | Bird in batches | 1.00027 | 1.00035 | 1.6666 | 1.9999 | 1767.2 | |
| 1000 | H-DSMC, order 2 in 5 parts | 1.00003 | 1.00071 | 1.6646 | 1.9986 | 824.6 | 2.14 |
| 1000 | H-DSMC, order 3 in 6 parts | 1.00034 | 1.00024 | 1.6662 | 1.9958 | 705.5 | 2.50 |

A scatter is 0.0013: in all six the flight and the turning are within one
scatter of 1 and of each other.

M4, a turning that starts cold:

| Kelvin | Contestant | The turning nears the flight in (a fit) | The difference falls to 1/e in | Seconds of card | Bird's over it |
| --- | --- | --- | --- | --- | --- |
| 300 | Bird in batches | 1.849 | 1.013 | 4099.4 | |
| 300 | H-DSMC, order 2 in 5 parts | 1.830 | 1.014 | 1824.2 | 2.25 |
| 300 | H-DSMC, order 3 in 6 parts | 1.837 | 1.007 | 1399.4 (another card) | 2.93 |
| 1000 | Bird in batches | 2.164 | 1.155 | 2311.5 | |
| 1000 | H-DSMC, order 2 in 5 parts | 2.151 | 1.153 | 943.4 | 2.45 |
| 1000 | H-DSMC, order 3 in 6 parts | 2.157 | 1.151 | 846.3 | 2.73 |
| 2000 | Bird in batches | 2.635 | 1.394 | 1910.8 | |
| 2000 | H-DSMC, order 2 in 5 parts | 2.649 | 1.389 | 834.9 | 2.29 |
| 2000 | H-DSMC, order 3 in 6 parts | 2.634 | 1.393 | 756.2 | 2.53 |

All end at one temperature: the flight and the turning are between 0.5998
and 0.6011 in every run, where three fifths of the start is 0.6004 and a
scatter is 0.0013. The fitted times are up to 1.0% apart (the order 2 at
300 kelvin); without a fit, the difference falls to 1/e within 0.6% of
Bird's time in every run (0.59% for the order 3 at 300 kelvin, 0.4% for
the others).
The seconds are of single runs. Carbon dioxide costs most where it is
cold: a gas that starts at 300 kelvin with a cold turning ends at 180,
where the well is four times the temperature. Against nitrogen's runs, on
other cards, M4 took 3.4 times as long with Bird at 300 kelvin and 1.8
times at 1000, where 2.3 had been expected at 300.

**M5** was made smaller before it was run. As it was sized (two million
molecules in a wave of 100 mean free paths, four temperatures, 18 runs)
one run takes a card 3 to 20 hours by the seconds a step of M3 and M4.
The author cut it to 300 and 1000 kelvin with Bird's scheme and the order
3, and to a million molecules in a wave of 50 (`shorter-wave`), which
dies in a quarter of the time. The dropped runs are numbered and left
out, so the finished ones keep their numbers. Its first two starts were
lost: one was stopped after three minutes so that a run keeps its whole
curve, and one made its checks and then did not know the shorter wave
(about 3.8 dollars in all). A job now lays out its runs before its checks.

The shorter wave was held against a gas whose viscosity is known (Maxwell
molecules, a million particles, the order 3, on the laptop: a check of
the code and no result). At the step of 0.5 mean collision times it gives
the viscosity 0.8% too low (64 seeds, error 0.13%), and the longer wave
does the same (1.2%, 15 seeds, error 0.15%), at a wave of three heights;
at the step of 0.25 it is 0.3% high (21 seeds, error 0.17%). So this is
of the step and not of the length of the wave, and the step of nitrogen
is 0.06 at 300 kelvin and 0.05 at 1000. One run of a million has a
scatter of 1.0% in it (the 64 seeds at the height 0.6), so one run of M5
can say no more than that.

Nitrogen's four runs (21 December 2026, Bird's scheme and the order 3 of
a temperature on one card, 132 checks and none failed on each):

| Kelvin | Scheme | Viscosity over the paper's | Seconds to the end |
| --- | --- | --- | --- |
| 300 | Bird | 1.0004 | 3686 |
| 300 | order 3 | 1.0140 | 1375 (2.68 times as fast) |
| 1000 | Bird | 0.9982 | 4661 |
| 1000 | order 3 | 1.0117 | 1755 (2.66 times as fast) |

All four lie within 1.4 scatters of 1. The heights of the two waves differ
by 0.0012 in the root of the mean square over 63 to 65 looks at both
temperatures, where the noise of two gases of a million is 0.0014. The
order 3 is high at both, by 1.3% in the middle, which two runs of one
seed cannot tell from noise. In argon with 50 million atoms the same
scheme at the same collision fraction gives 1.0018 (two runs) and Bird's
1.0027 (three), so nothing of the kind is in the scheme there.

**M9, M10 and M12: the speed** (21 December 2026, H100 cards, one timing
each). The seconds of the card for a unit of the time of the gas; the
number by which the order 3 is as fast is against the fastest of Bird's
three steps:

| Gas, kelvin | Molecules | A cell | Bird at 1.2 | at 2.4 | at 4.8 | Order 3 at 2.4 | Times as fast | |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| nitrogen, 300 | 1 million | 500 | 69.3 | 58.0 | 55.0 | 22.2 | 2.48 | one card |
| nitrogen, 300 | 10 million | 500 | 187.1 | 168.0 | 160.8 | 70.8 | 2.27 | one card (the steps 1.2 and 2.4 on another) |
| nitrogen, 300 | 10 million | 50 | 175.4 | 177.2 | 165.0 | 71.7 | 2.30 | two cards |
| nitrogen, 300 | 10 million | 50 000 | 195.8 | 171.4 | 160.9 | 70.5 | 2.28 | two cards |
| nitrogen, 6000 | 10 million | 500 | 249.2 | 226.8 | 227.3 | 110.0 | 2.06 | one card |
| carbon dioxide, 300 | 10 million | 500 | 408.7 | 378.0 | 359.7 | 146.8 | 2.45 | two cards |

Bird's fastest step is the longest of the three in all but the hot gas,
where the two longer ones are level; a longer one was not timed. Two
cards differ little: the order 3 took 71.4 and 70.8 in nitrogen, and
146.8 and 144.4 in carbon dioxide, and the ways that two cards both
tried differ by at most 6 in a hundred, most of them by less than 3. No
run of the first card in cells of 50 000 was made on the second. In cells
of 50 the order 3 made 57 of
a thousand collisions in cells that held so many molecules at the time
that they were over its longest step, as it does in argon.

Four of Bird's timings were made twice. The trial of the ways had 1800
seconds and came to the batches whose pairs are tested first last of all;
at the step 4.8 with ten million molecules (and at 2.4 in carbon dioxide)
it never came to them, and they are the fastest in every gas of followed
paths with ten million, about twice as fast as the next. The first
timings of M9-071, M10-083 and M9-156, M9-157 are therefore not to be
used, and the files `molecules-M9M10-again-*` and
`molecules-CO2-M9-again-*` hold the ones that are. The shorter trial of
those two jobs in turn cut the order 3 short in M10-087 and in carbon
dioxide's M9-159, which are not to be used from them. A trial now takes
the ways that are known as the fastest first, and leaves one thread to a
cell out in cells of more than 5000 where paths are followed: it held a
card for an hour and a half in cells of 50 000 and was stopped by hand.

**M11: each idea alone** (nitrogen, 10 million molecules, cells of 500).
A unit of the time of the gas takes the order 3 189.7 seconds as it is
(a step of 0.4, every round waiting), 129.4 with rounds that do not wait,
196.8 with its step in six parts, and 71.4 with both. Against Bird's
fastest that is 0.85, 1.24, 0.82 and 2.25 times as fast: neither brings
the gain alone.

**M6 at Mach 2.0** (a million molecules, one card, 132 checks and none
failed). The path over the thickness is 0.2250 with Bird's scheme and
0.2349 with the order 3, which took 2262 seconds to the end against 5673
(2.51 times as fast). In a cheap model gas one run of this size scatters
by about 0.008, so the two are level. Alsmeyer (1976) has 0.215 by the
steepest of the slopes in the inset of his Figure 9, read off the scan by
eye (`paper/literature/data`; first read as 0.216), and bars from 0.203 to
0.223 in his Figure 10: both waves are thinner than his, Bird's by a
little more than his bar and the order 3's by more than that. Between a
quarter and three quarters of the rise ours are 2.34 and 2.49 mean free
paths wide and his 2.54 (`paper/second/molecules.py` reads them off the
profiles; a first reading gave 2.36 and 2.43). The density itself is within 0.022 of his
everywhere (root of the mean square 0.011 with Bird, 0.008 with the order
3), of a rise of 1. The turning is half risen 0.2 mean free paths ahead
of the density in both.

**M6 at Mach 6.1** (a million molecules, one card, 132 checks and none
failed). The path over the thickness is 0.3533 with Bird's scheme and
0.3603 with the order 3, which took 6262 seconds to the end against 15 013
(2.40 times as fast). One run of this size scatters by about 0.0025 in a
cheap model gas (0.0048 over 15 seeds of a quarter of the particles), and
the fit of the steepest place by more, 0.004 to 0.005, from the scatter of
the cells of these two runs. A wider fit gives 0.349 to both. So the two
are level, and their densities differ by 0.0034 (root of the mean square),
which is the scatter of the cells. Alsmeyer has 0.349 by the inset of his
Figure 9 and three points of 0.340, 0.351 and 0.345 near this Mach number
in his Figure 10, with bars from 0.333 to 0.357; he gives about 4 in a
hundred for this number. Bird's run is 1.2% above his 0.349 and the order
3 3.2%. Between a quarter and three quarters of the rise ours are both
1.58 mean free paths wide, and so is his. One thing does not agree: behind
the wave our density comes up more slowly, 0.932 and 0.934 of its rise two
paths behind the middle where his is 0.963, the same with both schemes. The
largest gap is 0.031, his error for the density is 1 in a hundred, and the
cause was not looked for. The turning is half risen 0.78 mean free paths
ahead of the density in both, against 0.2 at Mach 2.0: more at the higher
Mach number, as Robben and Talbot (1966) found, whose gas was colder. The
readings of his figures are in `paper/literature/data/nitrogen_shock_*`.

**What it cost.** 29.4 dollars of H100: 1.7 for the first checks that
were stopped, 1.4 for M1 and M2, 12.1 for M4 (7.6 for its first two jobs
and 4.5 for the three runs at 3000 kelvin), and 14.3 for M3 (11.1 for
the first three jobs and 3.15 for the three runs that they left). About
6.9 of it is the checks before each job, and about 5 the two runs with
one thread to a cell that did not end. A run of a million molecules to
the time 20 costs about 70 cents with H-DSMC and 1.5 to 1.8 dollars with
Bird in batches, with the trial of its ways. Carbon dioxide's M1 and M2
cost 3.41 dollars more (2857 seconds of card, 2771 of them the checks),
which makes 32.8; its M3 and M4 43.6 dollars (36 576 seconds of card in
six jobs, 8350 of them the checks), which makes 76.4.

M5 cost 21.4 dollars with its two lost starts (3.8), M9 to M12 with
everything made twice and the card that was stuck 68.4 (of which about 7
were lost on that card and 12 went to Bird's timings made again), and M6
11.9 at Mach 2.0 and 28.0 at Mach 6.1. That makes about 206 dollars for
the molecules so far.

**On the laptop**, with the made-up rod and with nitrogen: the 56 checks
pass. The checks of argon pass as before (48 of its paths, 50 of the flow
and those of the shock wave), and the kernels of every other gas are
letter for letter the text they were.

# For the paper

What was added to the programs of this folder for the paper (the folder
`paper`), with what it found.

**The short collision.** The kernels of one cell have the collision of
Maxwell molecules written out on its own again (`collide` in
`kernels.h`). When the collision was made to serve every gas, a step of
H-DSMC with a billion particles went from 69 to 80 ms on an H100, and
nothing showed it, since the digits were the same. With the short one it
is 69 again. A check holds the two to each other, digit for digit.

**The stages of Runge and Kutta** (`Stages` in `layout.py`, and the
contestants `stages-2`, `stages-3` and, in parts, `stages-3-4`). The
orders 2 and 3 can also be made of steps of Nanbu's scheme on parts of
the gas. Blocks K and L of `experiment.py` hold them beside H-DSMC in one
cell, and block W5 of `shock_matrix.py` in a shock wave:

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix shock --blocks W5 --tag stages
```

It has the same error near equilibrium, one 1.6 to 2.4 times smaller in
the fourth moment, and steps of up to 1. In one large cell it is as fast
to about 3%. In the shock wave of a model gas, in cells of 500, it is 5
to 25% slower as it is made here, where its part of a cell is mixed again
before each later round; in argon whose paths are followed it is as fast
to 5%.

**The shock wave** (`shock.py`, `shock_checks.py`, `shock_matrix.py`): a
stream onto a mirror, which sends a wave back through it. Its profile,
its thickness and its asymmetry are measured on the card.

**Argon's own force** (`argon_force.py`, the gas `argon` of `gases.py`).
The force between two atoms of argon as quantum mechanics gives it
(Jaeger, Hellmann, Bich and Vogel 2009), in the place of that of
Lennard-Jones. The formula is too long for the inner loop of a path, so
the kernels take a table of it: 512 cubic pieces in the square of the
distance, whose energy is the formula's to a part in a million. The force
goes behind the numbers of the gas, and a graphics processor has kernels
compiled for it alone, so that Lennard-Jones costs what it did. With it
the gas is as viscous as argon is measured to be, to 0.13% from 300 to
8000 kelvin, where Lennard-Jones is 2% over at 300 and 8% under at 8000.
A collision by the table takes longer: a step of ten million particles is
1.3 times as long for Bird's scheme and 1.6 times for the third order.

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix shock --blocks W6 --split 2e+07:5 --tag shock-own
modal run gpu/flow_modal.py --what runs --card H100 --matrix path --blocks P6,P8 --from-seed 2 --tag path-again-2
```

The first makes the shock waves with it, the second the timings of argon
again, with both forces, on a card of its own.

**A stream past a cylinder** (`stream.py`, `stream_checks.py`,
`stream_matrix.py`): a flow in two dimensions, at Mach 10. New particles
come in at a circle about the cylinder and leave at it, and the wall keeps
count of the pressure, the friction and the heat that it is given. The
cells are thin at the wall and grow outwards. The collisions are made by
the same kernels as in the other flows, in cells that are of many sizes.

```bash
python3 gpu/stream_checks.py
modal run gpu/flow_modal.py --what runs --card H100 --matrix stream --blocks C1,C2,C3,C4,C5,C6 --split 2e+07:4 --tag stream
python3 gpu/stream_pictures.py
```

The last takes the pictures out of the results, which would be hundreds
of megabytes with them, into one file of those that the paper draws.

At the three densities of Lofthouse (2008) the curves along the wall lie
on the published ones. The drag is 0.9 to 1.5% under the published one and
the heat at the front 2 to 4%, for every scheme alike; finer cells, more
particles and a wider circle do not change that. A step is divided into
as many parts as the densest cells at the wall need, though most of the
flow is thin. So with a cheap collision and 130 particles to a cell the
rounds of H-DSMC are nearly empty: the third order ran at 0.76 of the
speed of Bird's scheme at the step 0.01, 1.21 at 0.02 and 0.60 at 0.04.
With 500 and more to a cell it is 1.1 to 1.3 times as fast.

**Beside SPARTA** (`sparta/`): the sheared gas and the cylinder in the DSMC
code of Sandia, to hold ours against one that others wrote. `in.sheared`
and `in.cylinder` are its inputs, `sparta_runs.py` gives them their numbers
and reads what comes out, `sparta_modal.py` builds the code for the card
and runs it there, and `sparta_laptop.py` runs the two lower densities of
the cylinder on one processor.

```bash
modal run gpu/sparta/sparta_modal.py --what speed
modal run gpu/sparta/sparta_modal.py --what beside
modal run gpu/sparta/sparta_modal.py --what cylinder
modal run gpu/sparta/sparta_modal.py --what cells
python3 gpu/sparta/sparta_laptop.py path/to/spa_serial
```

Cards of one kind are not all as fast: a lone thread took a third longer on
some than on the one of block F3. So `--what beside` times SPARTA and our
own code (`ours.py`) in turn on one card, on three cards, and the paper
takes its numbers from there. With 20 000 cells and more the third order is
2.8 to 3.4 times as fast as SPARTA at the fastest of four settings, and
with fewer 7 to 48 times. Our Bird's scheme with one thread to a cell is
already 2.4 to 3.2 times as fast as SPARTA, which is a general code and
carries more than our flows need: that part is owed to the code, not to
the method. It was 4.37 dollars of an H100.

The drag of the cylinder is 0.8 to 1.4% under the published one in SPARTA
too, and ours to 0.1% when both settle for the same time. At the highest
density the wake fills slowly: block C7 of `stream_matrix.py` has it after
146 and 480 units of time, beside the 240 of C3.

```bash
modal run gpu/flow_modal.py --what runs --card H100 --matrix stream --blocks C7 --tag stream-settle
```

**The lengths of the paths** (`path_lengths.py`): how many steps the path
of a colliding pair of argon takes: 377 in the mean, over 2,149 for one
in ten thousand, and 4,428 for the longest of 400 000.

**A picture of the vortices** (block V of `second_matrix.py`): the gas of
Test 11 in one copy of 12 million particles, and the field of its ring.
At the speed 2.3 the third order has a ring of 3.41% of the speed of the
cylinder and Bird's scheme 3.42%. At 1.56, under the critical speed of
the gas, Nanbu's scheme at the step 0.5 has one of 1.96% and the two
others none. It was 2.18 dollars of an H100.
