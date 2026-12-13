# The collision step on a graphics processor

This folder holds the experiment of step 12 of the build plan: the
collision step of H-DSMC against Bird's scheme and Nanbu's on a graphics
processor, from a million particles to a billion.

It stands apart from the crates. The crates take no dependency and are the
solver; this folder is an experiment on the collision step alone, in a gas
that does not move, and needs Python, a C compiler and, for the graphics
processor, CuPy.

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
