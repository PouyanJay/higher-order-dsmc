# The collision step on a graphics processor

This folder holds the experiment of step 12 of the build plan: the
collision step of H-DSMC against Bird's scheme and Nanbu's on a graphics
processor, from a million particles to a billion.

It stands apart from the crates. The crates take no dependency and are the
solver; this folder is an experiment on the collision step alone, in a gas
that does not move, and needs Python, a C compiler and, for the graphics
processor, CuPy.

A second experiment, of a whole flow with its flight and its walls, is in
the same folder and is described in the second half of this file.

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
