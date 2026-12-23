# Collisions on parallel hardware, and collisions that are costly

State of the search: 15 December 2026. Every source carries a note of how much of it was read: **full**, **partly** (the sections that matter here), **abstract**, **record** (the entry in an index only), **snippet** (a search result only), **code** (the public source was read), or **second-hand** (what another reader wrote about it).

Words used below. A *pair-once* scheme lets a particle into at most one pair of a step. The *collision fraction* ζ is the mean number of collisions of a particle in one step. A *round* is a set of pairs in which no particle appears twice. "Not found" means that the searches described here did not turn it up.

---

## (a) Short answers

**1. Is "one thread to a cell, pairs in sequence" the common practice?**
Yes, for the codes whose collision loop could be checked. It is stated by SPARTA, by Su and others, by Lo and others, and by Zabelok and others, and it is in the source of SPARTA and of the code of Gladkov and others. Lehe and others call it the usual default in plasma codes. It is not universal. At least five codes do something else, and one of them (a public code, November 2026) already runs Bird's pairs on a GPU in conflict-free batches with the same result as in sequence. "As GPU codes usually run it" is justified. "As all GPU codes run it" is not.

**2. Has anyone published Bird-accurate collisions from independent pairs?**
Partly, in three separate pieces.
- *Independent pairs, one set to a step*: an old idea (1988 to 1990), first order in the step.
- *Several rounds of independent pairs in one step*: published for FPGAs by Bhattarai and others as "half-split-shuffle". It comes close to Bird's scheme by making the rounds short. Each round is still a first-order step.
- *Higher order from groups of particles sorted by their number of collisions*: published by Pareschi and Russo (2001) and for any order by Trazzi, Pareschi and Wennberg (2009). They make the collisions one after another by recursion and say nothing of parallel machines.

The three together, that is higher order *and* made in a few rounds at once, were not found.

**3. Trajectory collisions: how are they grouped, and does anyone avoid waiting for the longest?**
Trajectories take from 25% to more than 99.9% of the run time. Codes keep to one collision per particle in a step, or accept a wrong result for repeats. Norman (2013) already keeps threads busy: a thread that finishes a path takes the next one from a shared counter. But the step waits until all paths are done, and a path that outlives the step is thrown away. Carrying unfinished paths into later rounds while keeping the order of each particle's collisions was not found. Outside gas dynamics the same budget idea is well known for *independent* histories (neutron transport, path tracing).

**4. Who makes several collision steps in one flight step?**
It is known practice, mostly to keep pair-once schemes valid. Ren, Liu and Jin call it usual for the Nanbu-Babovsky scheme. Daultry Ball and others use 10 to 20 collision steps for trajectories. WarpX offers both directions as options. The reverse, collisions less often than flight, is built into Bird's 2007 algorithm. So the paper should present its step in parts as a known device that suits H-DSMC, not as new.

---

## (b) What is known

### Question 1. How GPU codes make the collisions of a cell

**The common way.** Bird's pairs are drawn one after another, and a particle may be drawn again. The pairs of a cell therefore depend on each other, while the cells do not. Most GPU codes take the easy consequence: the cell is the unit of work, and one thread makes all its pairs in a loop.

| Code or paper | Work of one thread | How this is known |
|---|---|---|
| SPARTA with Kokkos | One cell, all attempts in a loop | Stated in Plimpton and others 2019, Section 2.8 (partly); in the slides of 2017 (partly) and 2023 (full); and in the current source, `collide_vss_kokkos.cpp` (code, 15 December 2026) |
| Su and others 2012 | One cell, pairs in sequence | Stated, Algorithm 4 (partly) |
| Lo and others 2014 | One cell | Stated (partly) |
| Zabelok, Arslanbekov and Kolobov 2015 (UFS) | One cell | Stated (full) |
| Gladkov and others 2012 | One cell, pairs in a loop | Their public code, `ComputeBirdCollisionsNoMTDev` (code); paper itself: abstract |
| Celoria 2022 (OpenACC) | One cell, sequential loop inside | Stated (full) |
| Comet 2024 (Zhang) | One mesh element, pairs in a loop | second-hand: a listing copied into public reading notes [N1]; paper: abstract |
| CHAOS 2015 and 2017 (Jambunathan and Levin) | One leaf of the octree | second-hand [N1]; papers: record |
| Three small public CUDA codes | One cell, pairs in a loop | code [N2] |

Lehe and others (2025, abstract) write that popular particle-in-cell codes do the same by default. Bhattarai (2025, partly) calls Bird's no-time-counter scheme inherently sequential within a cell. This supports the paper's baseline well.

**The exceptions.** They matter, because a reader may know them.
- *Goldsworthy 2014*: a block of threads to a cell, one thread to a collision sub-cell (second-hand [N1]; paper: record). Sub-cells hold different particles, so there is no conflict.
- *Bettencourt and Moore 2015* (full, slides): Bird's pairs with locks. Several threads work in one cell. Each claims its two particles with an atomic operation. It was up to 4 times faster with six kinds of collision, and 17 to 21% *slower* for simple elastic ones. They note that repeatable results need one thread to a cell.
- *WarpX* (Lehe and others 2025: abstract; `BinaryCollision.H`: code): one thread to an independent pair. Up to about 4 times faster when a GPU holds few cells, and similar otherwise. This works because the pairing is pair-once already.
- *VLEO Particle Solver* (public code, read; `Dsmc.cpp`, commit of 13 November 2026) [N3]: **Bird's pairs in conflict-free waves.** A team of 32 threads takes the candidate pairs of a cell 256 at a time. A pair is made once all earlier pairs that share a particle have been made. Its tests require the result to be identical to the bit to the sequential loop. On one GPU the whole run went from 2.75 to 2.21 s in one case and from 5.12 to 3.52 s in another.
- *A public CUDA code of 2026* [N4] (code): Bhattarai's half-split-shuffle rounds in cells of 300 particles or more, one thread to a cell in the rest. Its notes report up to 21% on the whole run.

**The share of the collisions in a step.** The published range is wide.

| Source | Collisions, share of GPU time |
|---|---|
| SPARTA example profile, 2023 slides | 8.8% |
| Zabelok and others | 27% |
| Lo and others 2014, five timings | 34 to 43% (worked out here from their Table 1) |
| VLEO Particle Solver, one thread to a cell | 42% and 69% |
| The same, in waves | 25% and 52% |

SPARTA's authors add that the collisions can dominate when cells hold many particles (Plimpton and others 2019). "9 to 27%" is therefore too narrow.

**Not found, or not a pair scheme.** No GPU version of PICLas, MONACO, dsmcFoam or hyStrath was found. The front page of PICLas speaks of MPI only. "OpenDSMC" and "CUBA" could not be identified as GPU codes. Li and others 2022 port an unstructured code with OpenACC; their abstract does not say how pairs are shared out. Kashkovsky and others (2012, 2014) were seen as abstract or record only. GPU codes of the UGKWP kind (Fan and others 2023; Yu and others 2024) use relaxation models and make no pair collisions. Frezzotti, Ghiroldi and Gibelli (2011) report that plain DSMC did not port well to a GPU and chose another method, with the collision integral by Monte Carlo on a velocity grid.

### Question 2. Accurate collisions from independent pairs

**One set of independent pairs to a step.** McDonald and Baganoff (1988) and Baganoff and McDonald (1990, abstract) decide each collision pair by pair, so that vector and SIMD machines can make all pairs at once. Dagum (1988, full) did this on the Connection Machine: after a sort, each even particle of a cell meets its odd neighbour. He states that Bird's scheme can be made parallel only at the level of the cell. The plasma scheme of Takizuka and Abe (1977) pairs every particle once, and Almgren-Bell and others (2025, full) run it as a flat loop on GPUs. All of these are pair-once. Pareschi's lecture notes (partly) say what that costs: Nanbu-type schemes converge to the time-discrete equation and are first order, while Bird's converges to the Boltzmann equation itself.

**Several rounds in a step, each first order.** This is the nearest published thing to "rounds". Bhattarai's half-split-shuffle (thesis 2025, partly; chapter 2026 and conference 2025: record) works so:
1. Pair the first half of the cell's particles with the second half.
2. Collide each pair with its probability divided by the number of rounds.
3. Shuffle, and repeat.

With 20 particles in a cell and a step of a tenth of the mean collision time, one round gives a wall heat flux several percent off, and two rounds come within 1% of Bird's scheme. The thesis gives no order in time. By its construction each round is a Nanbu step of length Δt/N, so the error should fall as 1/N (inferred here). H-DSMC instead chooses *which* particles meet in which round, so that m rounds give order m.

**Higher order, not parallel.** The time relaxed methods start from Wild's sum. Trazzi, Pareschi and Wennberg (2009, partly) sort the particles of a cell by the number of collisions each will have in the step (their Algorithm 4.2), and build the group with n collisions from groups with k and n−k−1 (Algorithm 4.3). They use each particle once in a collision tree, so momentum and energy are kept exactly, provided that the Maxwellian is sampled in a conserving way. They state that the scheme cut off at m is of order m in time. Particles beyond the cut-off get velocities from the local Maxwellian. The orders 1 and 2 are those of Pareschi and Russo (2001, record; described in Ren and others and in Pareschi's notes).

This is the closest relative of H-DSMC, and it touches the first claim of newness. Groups, recurrence and "any order" are shared. The differences are:
- H-DSMC has no Maxwellian. Its weights add up to one by themselves, which limits the step to ζ ≤ 2/(m+1).
- Their collisions are made by recursion, tree by tree. A pair waits for the pairs below it, and stored partners are used as they turn up. No rounds and no parallel use are described. No parallel version by others was found.

A fair reader may say that the same groups could be made in rounds. The paper should say so first.

**Batches that give Bird's result exactly.** Drawing the pairs first, letting the earliest pair win each particle, and making the winners at once is a known technique in computer science. Blelloch and others (2012, snippet) call it deterministic reservations, and Shun and others (2015, snippet) use it on similar dependent loops. It has now reached particle codes three times:
- The VLEO Particle Solver, above, for DSMC on GPUs.
- NORI (Zier and others, October 2026, partly), a GPU code for dark matter whose particles scatter off each other. Accepted events get a random priority and are applied in that order. The authors note that groups of events with no common particle can be applied at once, tried it on a GPU, gained little because few particles scatter, and went back to a serial list. All probabilities are fixed before any velocity changes, so the scheme has an error in the step that Bird's does not have.
- OpenGadget3 (Fischer and others 2026, partly; first described in 2021): between processors, rounds of processor pairs with no processor in two pairs; within one, a lock on each particle.

Berenbrink and others (2020, partly) do the matching thing for agents with a few states: they draw the length of a run with no repeated agent, and make that run at once. The law is that of the sequential process. It works on counts of agents, so it does not carry over to velocities. Petrack and Doty (2025, abstract) extend it to chemical reactions.

**Graph colouring** of the pairs of a cell was not found under that name.

| Scheme | Pairs of a round | Rounds in a step | Error of the collision step in time | Hardware |
|---|---|---|---|---|
| McDonald and Baganoff; Dagum | Neighbours after a sort | 1 | First order (pair-once) | Vector, Connection Machine |
| Takizuka and Abe; WarpX; Almgren-Bell and others | Shuffled pairs | 1 | First order (pair-once) | GPU |
| Half-split-shuffle | Half against half, shuffled | N, chosen | First order in Δt/N (inferred here) | FPGA; one public GPU code |
| Bettencourt and Moore | As locks allow | Not fixed | As Bird's, if the order of locking is harmless (inferred here) | GPU, CPU |
| VLEO waves | Independent pairs of Bird's list | As many as the list needs | None (same pairs, same order) | GPU |
| Trazzi, Pareschi and Wennberg | By recursion | None described | Order m | Serial |
| H-DSMC | From groups by number of collisions | m | Order m | GPU |

### Question 3. Collisions followed along their path

**Where it comes from.** Matsumoto and Koura (1991, abstract) used the Lennard-Jones potential with the null-collision method for an argon shock. Koura (1997, 2002, abstracts) joined DSMC to classical trajectories for nitrogen. Norman, Valentini and Schwartzentruber (2013) moved this to GPUs, and it became "direct molecular simulation" (Schwartzentruber, Grover and Valentini 2018, record). It now reaches cylinders and wedges (Valentini and others 2021, abstract; 2024, record).

**How pairs are chosen.** Always by Bird-like candidates with a bound on the cross section. They differ in what they do with repeats:
- *Grover* (thesis 2018, partly) states that a particle should not have more than one collision in a step, and caps the pairs at half the particles (his Eq. 3.3).
- *Bruno, Frezzotti and Ghiroldi* (2015, partly) compute all paths of a step at once. A particle may then have two results. It keeps the last one. They say this cannot be fully removed, and take steps of 0.002 to 0.0026 of the mean collision time.
- *Daultry Ball, MacArt and Sirignano* (2026 and December 2026 preprint, partly) split the collision phase so that a cell never has as many candidate pairs as particles. A particle can still be drawn twice, and they do not say what happens then.

So the trajectory codes are pair-once schemes kept accurate by short steps, or near to it. H-DSMC's argument, that independent pairs need not mean first order, speaks directly to them.

**Steps.** Norman (thesis 2013, partly) used about 1/40 of the mean collision time in argon and 1/50 in nitrogen. The reason is that the cross section for trajectories is larger than that of a hard-sphere model.

**Share of the run time.**

| Source | Share of the trajectories or scattering |
|---|---|
| Norman 2013, nitrogen | Above 99.9% |
| Daultry Ball and others | One step of 10⁶ particles on a GPU: 32 s with trajectories, 0.14 s with a model |
| Shoja Sani, Roohi and Stefanov (2602.13601) | 57.5%, on a CPU |
| Roohi, Shoja-Sani and Stefanov (2602.21244) | 25 to 30% |

**Argon does not need its paths followed.** For two atoms without inner structure the deflection depends on two numbers only, the energy and the impact parameter. It can be computed beforehand and looked up. Sharipov and Strapasson (2012a, b, abstracts) report that a Lennard-Jones or an ab initio potential then costs about as much as hard spheres. Roohi and others (2602.21244) describe that scheme as one of tables of deflection angles, and build such a table, 512 by 512, with a neural network. Shoja Sani and others (2602.13601) let a network give the angle. The paper's argon runs are therefore a stand-in for costly collisions, and should be called that. The real need is in molecules, where the outcome has too many inputs for such a table (inferred here).

**Paths of unequal length.** Norman's thesis gives the clearest account. On 131,072 nitrogen collisions, one collision to a thread was 42.9 times a CPU core when all were alike, and only 9.5 times with their natural lengths. He then let a thread that finishes take the next collision from a counter shared by its block. That gave about 32 times. He also sent the slowest collisions to the CPU. About 100,000 collisions to a GPU and step were needed to scale. Gentile (thesis 2015, skimmed) finds the same need for 100,000, and proposes grouping collisions of like cost.

What Norman does *not* do is the point here. The step ends when its last collision ends. A path still open at the end of a DSMC step is discarded, 0.25% of them in his nitrogen shock. He does suggest that long-lived pairs "could be extended over multiple timesteps", for a future treatment of three-body collisions. He did not build it, and did not discuss the order of a particle's collisions. Geistfeld (thesis 2023, skimmed) studies long-lived pairs but in separate sets of trajectories.

**Outside gas dynamics.** The idea of not waiting is old where the histories are independent.
- *Neutron transport.* Brown and Martin (1984, record) reorganised the work by events for vector machines. Hamilton, Slattery and Evans (2018, partly) give each history a budget of collisions, pack the survivors together, and go on. The best budget was near 10, and the gain up to 2.5 times. **This is the paper's budget and carry-over, for histories that never meet.**
- *Path tracing.* Van Antwerpen (2011, abstract) joins compaction with new paths in freed places. Novák and others (2011, record) do path regeneration. Laine, Karras and Aila (2013, abstract) split the work into queues by kind. Wald (2011, abstract) is a useful warning: compaction alone gave 12 to 16%.
- *Many small differential equations.* Hegedűs (2021; preprint partly) describes the same wait, a warp is as slow as its slowest thread, and lets finished systems be replaced from a pool.
- *Tasks that depend on each other.* Atos (Chen and others 2021, abstract) relaxes the barrier between rounds for graph problems on GPUs.

In all the first three, histories are independent, so no order has to be kept. H-DSMC's addition is the pair of counters that hold back a later pair while one of its particles is still in flight in an open collision. This combination was not found.

### Question 4. Several collision steps to one flight step, and the reverse

**Several collision steps.**
- *Ren, Liu and Jin* (2014, partly) describe it as usual for the Nanbu-Babovsky scheme: the step is cut into parts so that each particle is in at most one pair of a part, while flight keeps the full step. The reason is the limit of the pair-once scheme. This is the same reason, and the same device, as H-DSMC's step in parts.
- *Daultry Ball and others* use 10 to 20 parts in shocks, 15 over a plate, and 1 for plain DSMC. The reason is the larger cross section of trajectories.
- *Bhattarai* divides the step among the rounds of the half-split-shuffle, for accuracy.
- *WarpX* has `ndt_subcycle` (documentation read), for a long plasma step with collisions that need a finer one.

**Collisions less often than flight.**
- *Bird's 2007 algorithm* (Gallis and others 2008, partly; 2009, record): each cell has its own time, and makes collisions for a whole cell step once it lags by half of one. The global step is about 5 to 10 times shorter than the cell step. The reason is to save work where the gas is thin and to spread collisions over time.
- *WarpX* has `ndt_supercycle`.

**Not in SPARTA.** Its pages on collision options and global settings show no option for either. A thesis by Wishart (Sydney, 2004, contents page only) has sections on subdividing the time step that could not be opened.

For Bird's scheme the parts bring no accuracy to the collision step, because it has no error to remove. That they help H-DSMC more than its rivals is worth saying openly, and was not found elsewhere.

---

## (c) Nearest relatives, and how H-DSMC differs

| Relative | What it shares | What it lacks, or does otherwise |
|---|---|---|
| **Trazzi, Pareschi and Wennberg 2009**; Pareschi and Russo 2001 | Groups by number of collisions; any order m; particle used once in a tree; exact conservation | Tail replaced by a Maxwellian; other weights; pairs made by recursion; no rounds, no parallel use |
| **Bhattarai 2025, half-split-shuffle** | Rounds of disjoint pairs repeated within a step, made for parallel hardware | Every round is alike, so the order stays one; accuracy comes from more rounds |
| McDonald and Baganoff 1988; Dagum 1988; WarpX 2025 | Disjoint pairs, all made at once | One round, first order |
| **VLEO Particle Solver, November 2026** | The paper's baseline "Bird in batches", on a GPU, same result to the bit | It is Bird's scheme. The number of batches grows with the collisions, and the batches get small at the end |
| NORI, October 2026 | Random order of events, groups of events with no common particle, tried on a GPU | Probabilities from old velocities; parallel groups not kept; other physics |
| Blelloch and others 2012 | Earliest claim wins, rounds until done, same result as in sequence | A general technique, not a collision scheme |
| Berenbrink and others 2020 | Independent interactions made together with the exact law | Few-state agents counted by type; no velocities |
| **Norman 2013** | Threads refilled when a path ends | The step still waits for the last path; open paths discarded; carry-over only suggested |
| **Hamilton, Slattery and Evans 2018** | Budget for each history, survivors packed and continued | Histories never interact, so no order to keep |
| Bruno, Frezzotti and Ghiroldi 2015 | All paths of a step computed together, repeats faced openly | A repeated particle keeps the last result only |
| Ren, Liu and Jin 2014; Daultry Ball and others 2026 | Several collision steps to a flight step | Pair-once or Bird-like steps, no higher order |

**Wording that the sources support.**
- *Baseline*: "Most GPU codes give a cell to one thread, which makes its pairs in sequence (SPARTA, Su, Lo, Zabelok). A few share out the pairs of a cell."
- *First claim*: "Rounds of independent pairs are known, at first order. Higher order from groups of collided particles is known, in serial form. We did not find the two joined."
- *Second claim*: "Refilling finished threads within a step, and budgets for independent histories, are known. We did not find unfinished collisions carried across rounds with the order of each particle's collisions kept."

---

## (d) What could not be opened

- **Lehe and others 2025** and **Li and others 2022**: the publisher's site refused automated access. Abstracts only. WarpX's source was read instead.
- **Comet 2024 and Comet-3D 2025, CHAOS 2015 to 2018, Goldsworthy 2014, Kashkovsky 2012 and 2014, Liang 2014**: no legal open copy opened. What is said of the first three rests on public reading notes [N1] and should be checked in the papers before it is quoted.
- **Gladkov and others 2012**: abstract only. Their code was read.
- **Norman and others 2013 (J. Comput. Phys.)**: the thesis was read in its place. Page references must come from the thesis.
- **Pareschi and Russo 2001; Baganoff and McDonald 1990; McDonald and Baganoff 1988; Boyd 1991**: not read in full. Boyd's vectorised scheme may hold another way to keep pairs apart. It is the gap that matters most in Question 2.
- **Blelloch and others 2012; Shun and others 2015**: snippets only. Both have open copies and should be read before they are cited for detail.
- **Wishart's thesis (Sydney 2004)**: both repositories blocked automated access. Its sections on subdividing the time step bear on Question 4.
- **The CHAOS thesis (Illinois 2019)**: refused.
- **GPU codes for quasi-classical trajectories in chemistry**: two searches, nothing usable.
- Public codes can change. Those named here were read on 15 December 2026. None of them was run.

**Notes.**
- [N1] Public reading notes on GPU DSMC papers (in Chinese), github.com/superxcx/dsmcFoamGPU, dated 25 November 2026. Copies of publishers' files in the same place were not opened.
- [N2] github.com/ablackjoker/GPU_DSMC, github.com/xinxiangsama/cudaDSMC, github.com/Wontae-Lee/atlas-engine-dev.
- [N3] github.com/jovbos2208/GPU_DSMC, commit 702daf9, `docs/dsmc.md` Section 4, `benchmarks/README.md`. Timings are the authors' own, on a Radeon PRO W7700, for 0.18 and 0.37 million particles.
- [N4] github.com/stasostyk/DSMC, `collider_hss.cu` and its README. The authors believe it to be the first CUDA version.

---

## (e) BibTeX

Entries were checked against Crossref unless a note says otherwise. The note also gives what was read.

```bibtex
% ---------- GPU codes for DSMC ----------
@article{Plimpton2019,
  author  = {Plimpton, S. J. and Moore, S. G. and Borner, A. and Stagg, A. K. and Koehler, T. P. and Torczynski, J. R. and Gallis, M. A.},
  title   = {Direct simulation {Monte Carlo} on petaflop supercomputers and beyond},
  journal = {Physics of Fluids}, volume = {31}, number = {8}, pages = {086101}, year = {2019},
  doi     = {10.1063/1.5108534},
  note    = {Read partly: SAND2019-9819J}
}
@misc{SpartaKokkos2017,
  author = {Moore, Stan and Ibanez, Dan},
  title  = {{SPARTA Kokkos}: a massively parallel and multithreaded {DSMC} code},
  year   = {2017}, howpublished = {DSMC Workshop, Santa Fe, SAND2017-9006C},
  note   = {Slides, read partly. Checked on the title page only}
}
@misc{SpartaKokkos2023,
  title  = {{SPARTA}: build, run and performance with {Kokkos}},
  year   = {2023}, howpublished = {\url{https://sparta.github.io/pdf/sparta_2023_build_run_perf_kokkos.pdf}},
  note   = {Slides, read in full. Title as described by the file name; authors not verified}
}
@misc{SpartaSource,
  title  = {{SPARTA} source code, \texttt{src/KOKKOS/collide\_vss\_kokkos.cpp}},
  howpublished = {\url{https://github.com/sparta/sparta}}, year = {2026},
  note   = {Master branch, read 15 December 2026}
}
@article{Su2012,
  author  = {Su, C.-C. and Smith, M. R. and Kuo, F.-A. and Wu, J.-S. and Hsieh, C.-W. and Tseng, K.-C.},
  title   = {Large-scale simulations on multiple {Graphics Processing Units} ({GPUs}) for the direct simulation {Monte Carlo} method},
  journal = {Journal of Computational Physics}, volume = {231}, number = {23}, pages = {7932--7958}, year = {2012},
  doi     = {10.1016/j.jcp.2012.07.038}, note = {Read partly}
}
@article{Lo2014,
  author  = {Lo, M.-C. and Su, C.-C. and Wu, J.-S. and Kuo, F.-A.},
  title   = {Development of parallel direct simulation {Monte Carlo} method using a cut-cell {Cartesian} grid on a single graphics processor},
  journal = {Computers \& Fluids}, volume = {101}, pages = {114--125}, year = {2014},
  doi     = {10.1016/j.compfluid.2014.06.003}, note = {Read partly}
}
@article{Zabelok2015,
  author  = {Zabelok, Sergey and Arslanbekov, Robert and Kolobov, Vladimir},
  title   = {Adaptive kinetic-fluid solvers for heterogeneous computing architectures},
  journal = {Journal of Computational Physics}, volume = {303}, pages = {455--469}, year = {2015},
  doi     = {10.1016/j.jcp.2015.10.003}, note = {Read in full as arXiv:1503.00707}
}
@article{Gladkov2012,
  author  = {Gladkov, Denis and Tapia, Jos{\'e}-Juan and Alberts, Samuel and D'Souza, Roshan M.},
  title   = {Graphics processing unit based direct simulation {Monte Carlo}},
  journal = {SIMULATION}, volume = {88}, number = {6}, pages = {680--693}, year = {2012},
  doi     = {10.1177/0037549711418787},
  note    = {Abstract only; code read at \url{https://github.com/denglide/CudaDsmc}}
}
@mastersthesis{Celoria2022,
  author = {Celoria, Marco},
  title  = {Porting of {DSMC} to multi-{GPUs} using {OpenACC}},
  school = {Master in High Performance Computing, SISSA and ICTP}, year = {2022},
  url    = {https://iris.sissa.it/bitstream/20.500.11767/130793/1/Marco_Celoria_Thesis.pdf},
  note   = {Read in full. Title page checked; edition 2021--2022}
}
@article{Goldsworthy2014,
  author  = {Goldsworthy, M. J.},
  title   = {A {GPU--CUDA} based direct simulation {Monte Carlo} algorithm for real gas flows},
  journal = {Computers \& Fluids}, volume = {94}, pages = {58--68}, year = {2014},
  doi     = {10.1016/j.compfluid.2014.01.033}, note = {Record only}
}
@inproceedings{Zhang2024Comet,
  author    = {Zhang, Chonglin},
  title     = {{Comet}: development of an unstructured mesh direct simulation {Monte Carlo} code on {GPUs}},
  booktitle = {AIAA AVIATION Forum and ASCEND 2024}, year = {2024},
  doi       = {10.2514/6.2024-3951}, note = {Abstract only}
}
@inproceedings{Zhang2025Comet,
  author    = {Zhang, Chonglin},
  title     = {{Comet-3D}: {GPU}-accelerated three-dimensional direct simulation {Monte Carlo} code using unstructured mesh},
  booktitle = {AIAA SCITECH 2025 Forum}, year = {2025},
  doi       = {10.2514/6.2025-1532}, note = {Abstract only}
}
@inproceedings{Jambunathan2015,
  author    = {Jambunathan, Revathi and Levin, Deborah A.},
  title     = {A hybrid {CPU-GPU} parallel octree direct simulation {Monte Carlo} approach},
  booktitle = {22nd AIAA Computational Fluid Dynamics Conference}, year = {2015},
  doi       = {10.2514/6.2015-3057}, note = {Record only}
}
@article{Jambunathan2017,
  author  = {Jambunathan, Revathi and Levin, Deborah A.},
  title   = {Advanced parallelization strategies using hybrid {MPI-CUDA} octree {DSMC} method for modeling flow through porous media},
  journal = {Computers \& Fluids}, volume = {149}, pages = {70--87}, year = {2017},
  doi     = {10.1016/j.compfluid.2017.02.020}, note = {Record only}
}
@article{Jambunathan2018,
  author  = {Jambunathan, Revathi and Levin, Deborah A.},
  title   = {{CHAOS}: an octree-based {PIC-DSMC} code for modeling of electron kinetic properties in a plasma plume using {MPI-CUDA} parallelization},
  journal = {Journal of Computational Physics}, volume = {373}, pages = {571--604}, year = {2018},
  doi     = {10.1016/j.jcp.2018.07.005}, note = {Record only}
}
@inproceedings{Li2022,
  author    = {Li, Jin and Zhang, Zheming and Deng, Liang and Ding, Xin and Jiang, Dingwu and Wang, Pei},
  title     = {Massively parallel acceleration of unstructured {DSMC} computing},
  booktitle = {Proceedings of the 2022 6th High Performance Computing and Cluster Technologies Conference},
  pages     = {1--6}, year = {2022}, doi = {10.1145/3560442.3560443}, note = {Abstract only}
}
@inproceedings{Kashkovsky2012,
  author    = {Kashkovsky, A. V. and Shershnev, A. A. and Ivanov, M. S.},
  title     = {Efficient {CUDA} implementation in the {DSMC} method},
  booktitle = {AIP Conference Proceedings}, pages = {511--518}, year = {2012},
  doi       = {10.1063/1.4769582}, note = {Abstract only. Volume not given by Crossref}
}
@inproceedings{Kashkovsky2014,
  author    = {Kashkovsky, A. V.},
  title     = {{3D} {DSMC} computations on a heterogeneous {CPU-GPU} cluster with a large number of {GPUs}},
  booktitle = {AIP Conference Proceedings}, volume = {1628}, pages = {192--198}, year = {2014},
  doi       = {10.1063/1.4902592}, note = {Abstract only}
}
@incollection{Liang2014,
  author    = {Liang, Jie},
  title     = {Parallel direct simulation {Monte Carlo} using graphics processing unit with {CUDA}},
  booktitle = {Parallel Computational Fluid Dynamics}, series = {Communications in Computer and Information Science},
  pages     = {354--362}, year = {2014}, doi = {10.1007/978-3-642-53962-6_31},
  note      = {Abstract only}
}
@article{Frezzotti2011Boltzmann,
  author  = {Frezzotti, A. and Ghiroldi, G. P. and Gibelli, L.},
  title   = {Solving the {Boltzmann} equation on {GPUs}},
  journal = {Computer Physics Communications}, volume = {182}, number = {12}, pages = {2445--2453}, year = {2011},
  doi     = {10.1016/j.cpc.2011.07.002}, note = {Read as arXiv:1005.5405}
}
@article{Frezzotti2011Model,
  author  = {Frezzotti, A. and Ghiroldi, G. P. and Gibelli, L.},
  title   = {Solving model kinetic equations on {GPUs}},
  journal = {Computers \& Fluids}, volume = {50}, number = {1}, pages = {136--146}, year = {2011},
  doi     = {10.1016/j.compfluid.2011.07.004}, note = {Record only}
}
@article{Fan2023,
  author  = {Fan, Guochao and Zhao, Wenwen and Yao, Shaobo and Jiang, Zhongzheng and Chen, Weifang},
  title   = {The implementation of the three-dimensional unified gas-kinetic wave-particle method on multiple graphics processing units},
  journal = {Physics of Fluids}, volume = {35}, number = {8}, pages = {086108}, year = {2023},
  doi     = {10.1063/5.0166092}, note = {Abstract only}
}
@article{Yu2024,
  author  = {Yu, Hang and Xie, Wenjia and Ren, Weijie and Tian, Zhengyu},
  title   = {A piecewise-hierarchical particle count method suitable for the implementation of the unified gas-kinetic wave--particle method on graphics processing unit devices},
  journal = {Physics of Fluids}, volume = {36}, number = {10}, pages = {101703}, year = {2024},
  doi     = {10.1063/5.0227425}, note = {Abstract only}
}
@misc{VLEO2026,
  title  = {{VLEO} Particle Solver},
  howpublished = {\url{https://github.com/jovbos2208/GPU_DSMC}}, year = {2026},
  note   = {Source read; wave-parallel collisions in commit 702daf9 of 13 November 2026. Authors' names not verified}
}
@misc{StasostykDSMC2026,
  title  = {{DSMC} particle simulator ({CUDA})},
  howpublished = {\url{https://github.com/stasostyk/DSMC}}, year = {2026},
  note   = {Source and README read. Authors' names not verified}
}

% ---------- independent pairs ----------
@inproceedings{McDonald1988,
  author    = {McDonald, Jeffrey and Baganoff, Donald},
  title     = {Vectorization of a particle simulation method for hypersonic rarefied flow},
  booktitle = {23rd Thermophysics, Plasmadynamics and Lasers Conference}, year = {1988},
  doi       = {10.2514/6.1988-2735}, note = {Record only}
}
@article{Baganoff1990,
  author  = {Baganoff, D. and McDonald, J. D.},
  title   = {A collision-selection rule for a particle simulation method suited to vector computers},
  journal = {Physics of Fluids A: Fluid Dynamics}, volume = {2}, number = {7}, pages = {1248--1259}, year = {1990},
  doi     = {10.1063/1.857625}, note = {Abstract only}
}
@techreport{Dagum1988,
  author      = {Dagum, Leonardo},
  title       = {Implementation of a hypersonic rarefied flow particle simulation on the {Connection Machine}},
  institution = {Research Institute for Advanced Computer Science, NASA Ames Research Center},
  number      = {NASA-CR-185428, RIACS-TR-88.46}, year = {1988},
  url         = {https://ntrs.nasa.gov/citations/19890016584},
  note        = {Read in full. Checked against NASA NTRS}
}
@article{Boyd1991,
  author  = {Boyd, Iain D.},
  title   = {Vectorization of a {Monte Carlo} simulation scheme for nonequilibrium gas dynamics},
  journal = {Journal of Computational Physics}, volume = {96}, number = {2}, pages = {411--427}, year = {1991},
  doi     = {10.1016/0021-9991(91)90243-E}, note = {Record only}
}
@article{Takizuka1977,
  author  = {Takizuka, Tomonor and Abe, Hirotada},
  title   = {A binary collision model for plasma simulation with a particle code},
  journal = {Journal of Computational Physics}, volume = {25}, number = {3}, pages = {205--219}, year = {1977},
  doi     = {10.1016/0021-9991(77)90099-7}, note = {Record only}
}
@misc{Bettencourt2015,
  author = {Bettencourt, Matthew T. and Moore, Chris H.},
  title  = {Computational approaches to {DSMC} on next-generation processors},
  year   = {2015}, howpublished = {DSMC 2015 Conference, SAND2016-5006C},
  url    = {https://www.osti.gov/servlets/purl/1368829},
  note   = {Slides, read in full. Checked on the title page}
}
@phdthesis{Bhattarai2025,
  author = {Bhattarai, Saleen},
  title  = {Direct Simulation {Monte Carlo} Algorithm on Field-Programmable Gate Arrays},
  school = {UNSW Sydney}, year = {2025}, doi = {10.26190/unsworks/31903},
  note   = {Read partly. Checked against DataCite}
}
@inproceedings{Bhattarai2025FCCM,
  author    = {Bhattarai, Saleen and Peters, Edwin and O'Byrne, Sean and Petty, David},
  title     = {Performance modeling and comparisons of an {FPGA}-based direct simulation {Monte Carlo} solver},
  booktitle = {2025 IEEE 33rd Annual International Symposium on Field-Programmable Custom Computing Machines (FCCM)},
  pages     = {294}, year = {2025}, doi = {10.1109/FCCM62733.2025.00073}, note = {Record only}
}
@incollection{Bhattarai2026,
  author    = {Bhattarai, Saleen and O'Byrne, Sean and Peters, Edwin and Petty, David},
  title     = {Spatially-parallel collision scheme for implementing direct simulation {Monte Carlo} in field-programmable gate arrays},
  booktitle = {Rarefied Gas Dynamics}, series = {Springer Aerospace Technology},
  pages     = {401--409}, year = {2026}, doi = {10.1007/978-3-032-00094-1_38}, note = {Record only}
}
@inproceedings{Lehe2025,
  author    = {Lehe, Remi and Haseeb, Muhammad and Angus, Justin and Grote, David and Groenewald, Roelof and Formenti, Arianna and Huebl, Axel and Deslippe, Jack and Vay, Jean-Luc},
  title     = {An efficient {GPU} parallelization strategy for binary collisions in particle-in-cell plasma simulations},
  booktitle = {Proceedings of the Platform for Advanced Scientific Computing Conference},
  pages     = {1--8}, year = {2025}, doi = {10.1145/3732775.3733578}, note = {Abstract only}
}
@misc{WarpXSource,
  title  = {{WarpX} source code and documentation},
  howpublished = {\url{https://github.com/BLAST-WarpX/warpx}}, year = {2026},
  note   = {Development branch, \texttt{BinaryCollision.H} and the input parameters \texttt{ndt\_subcycle} and \texttt{ndt\_supercycle}, read 15 December 2026}
}
@misc{AlmgrenBell2025,
  author = {Almgren-Bell, James and Al Awar, Nader and Geethakrishnan, Dilip S. and Gligoric, Milos and Biros, George},
  title  = {A portable multi-{GPU} solver for collisional plasmas with {Coulombic} interactions},
  year   = {2025}, eprint = {2508.06771}, archiveprefix = {arXiv},
  note   = {Read in full. Checked against arXiv}
}
@article{Pareschi2001,
  author  = {Pareschi, Lorenzo and Russo, Giovanni},
  title   = {Time relaxed {Monte Carlo} methods for the {Boltzmann} equation},
  journal = {SIAM Journal on Scientific Computing}, volume = {23}, number = {4}, pages = {1253--1273}, year = {2001},
  doi     = {10.1137/S1064827500375916}, note = {Record only}
}
@article{Trazzi2009,
  author  = {Trazzi, Stefano and Pareschi, Lorenzo and Wennberg, Bernt},
  title   = {Adaptive and recursive time relaxed {Monte Carlo} methods for rarefied gas dynamics},
  journal = {SIAM Journal on Scientific Computing}, volume = {31}, number = {2}, pages = {1379--1398}, year = {2009},
  doi     = {10.1137/07069119X}, note = {Read partly as arXiv:1009.2768}
}
@misc{PareschiNotes2010,
  author = {Pareschi, Lorenzo},
  title  = {{Monte Carlo} methods for integro-differential equations, lecture 2},
  year   = {2010}, howpublished = {Lecture notes, Malaga},
  url    = {https://edanya.uma.es/NSPDE/images/lorenzo%20pareschi/lecture2.pdf},
  note   = {Read partly. Title from the running footer of the slides}
}
@inproceedings{Blelloch2012,
  author    = {Blelloch, Guy E. and Fineman, Jeremy T. and Gibbons, Phillip B. and Shun, Julian},
  title     = {Internally deterministic parallel algorithms can be fast},
  booktitle = {Proceedings of the 17th ACM SIGPLAN Symposium on Principles and Practice of Parallel Programming},
  pages     = {181--192}, year = {2012}, doi = {10.1145/2145816.2145840}, note = {Snippet only}
}
@inproceedings{Shun2015,
  author    = {Shun, Julian and Gu, Yan and Blelloch, Guy E. and Fineman, Jeremy T. and Gibbons, Phillip B.},
  title     = {Sequential random permutation, list contraction and tree contraction are highly parallel},
  booktitle = {Proceedings of the Twenty-Sixth Annual ACM-SIAM Symposium on Discrete Algorithms},
  pages     = {431--448}, year = {2015}, doi = {10.1137/1.9781611973730.30},
  note      = {Snippet only. Crossref dates it December 2014; the meeting was in 2015}
}
@inproceedings{Berenbrink2020,
  author    = {Berenbrink, Petra and Hammer, David and Kaaser, Dominik and Meyer, Ulrich and Penschuck, Manuel and Tran, Hung},
  title     = {Simulating population protocols in sub-constant time per interaction},
  booktitle = {28th Annual European Symposium on Algorithms (ESA 2020)}, series = {LIPIcs}, volume = {173},
  pages     = {16:1--16:22}, year = {2020}, doi = {10.4230/LIPIcs.ESA.2020.16},
  note      = {Read partly as arXiv:2005.03584. Checked against DataCite}
}
@misc{Petrack2025,
  author = {Petrack, Joshua and Doty, David},
  title  = {Exactly simulating stochastic chemical reaction networks in sub-constant time per reaction},
  year   = {2025}, eprint = {2508.04079}, archiveprefix = {arXiv},
  note   = {Abstract only. Checked against arXiv}
}
@misc{Zier2026NORI,
  author = {Zier, Oliver and Pakmor, Ruediger and Shen, Xuejian and Liu, Rongrong and Schleuss, Lucas and Vogelsberger, Mark and Hernquist, Lars},
  title  = {{NORI}: a {GPU}-accelerated code for simulating self-gravitating and self-interacting dark matter},
  year   = {2026}, eprint = {2610.37768}, archiveprefix = {arXiv},
  note   = {Read partly. Checked against arXiv}
}
@article{Fischer2026,
  author  = {Fischer, Moritz S. and Wiertel, Marc and Arido, Cenanda and Patil, Yashraj and Ragagnin, Antonio and Dolag, Klaus and Br{\"u}ggen, Marcus and Garny, Mathias and Robertson, Andrew and Schmidt-Hoberg, Kai},
  title   = {The cosmological simulation code {OpenGadget3}: implementation of self-interacting dark matter},
  journal = {The Open Journal of Astrophysics}, volume = {9}, year = {2026},
  doi     = {10.33232/001c.171159}, note = {Read partly as arXiv:2603.10107}
}
@article{Fischer2021,
  author  = {Fischer, Moritz S. and Br{\"u}ggen, Marcus and Schmidt-Hoberg, Kai and Dolag, Klaus and Kahlhoefer, Felix and Ragagnin, Antonio and Robertson, Andrew},
  title   = {{N}-body simulations of dark matter with frequent self-interactions},
  journal = {Monthly Notices of the Royal Astronomical Society}, volume = {505}, number = {1}, pages = {851--868}, year = {2021},
  doi     = {10.1093/mnras/stab1198}, note = {Skimmed as arXiv:2012.10277}
}

% ---------- collisions followed along their path ----------
@article{Matsumoto1991,
  author  = {Matsumoto, Hiroaki and Koura, Katsuhisa},
  title   = {Comparison of velocity distribution functions in an argon shock wave between experiments and {Monte Carlo} calculations for {Lennard-Jones} potential},
  journal = {Physics of Fluids A: Fluid Dynamics}, volume = {3}, number = {12}, pages = {3038--3045}, year = {1991},
  doi     = {10.1063/1.857848}, note = {Abstract only}
}
@article{Koura1997,
  author  = {Koura, Katsuhisa},
  title   = {{Monte Carlo} direct simulation of rotational relaxation of diatomic molecules using classical trajectory calculations: nitrogen shock wave},
  journal = {Physics of Fluids}, volume = {9}, number = {11}, pages = {3543--3549}, year = {1997},
  doi     = {10.1063/1.869462}, note = {Abstract only. Crossref misprints the first word of the title}
}
@article{Koura2002,
  author  = {Koura, Katsuhisa},
  title   = {Direct simulation {Monte Carlo} study of rotational nonequilibrium in shock wave and spherical expansion of nitrogen using classical trajectory calculations},
  journal = {Physics of Fluids}, volume = {14}, number = {5}, pages = {1689--1695}, year = {2002},
  doi     = {10.1063/1.1467059}, note = {Abstract only}
}
@article{Sharipov2012a,
  author  = {Sharipov, Felix and Strapasson, Jos{\'e} L.},
  title   = {Direct simulation {Monte Carlo} method for an arbitrary intermolecular potential},
  journal = {Physics of Fluids}, volume = {24}, number = {1}, pages = {011703}, year = {2012},
  doi     = {10.1063/1.3676060}, note = {Abstract only}
}
@article{Sharipov2012b,
  author  = {Sharipov, Felix and Strapasson, Jos{\'e} L.},
  title   = {{Ab initio} simulation of transport phenomena in rarefied gases},
  journal = {Physical Review E}, volume = {86}, number = {3}, pages = {031130}, year = {2012},
  doi     = {10.1103/PhysRevE.86.031130}, note = {Abstract only. An erratum exists: 10.1103/PhysRevE.86.049903}
}
@article{Norman2013,
  author  = {Norman, Paul and Valentini, Paolo and Schwartzentruber, Thomas},
  title   = {{GPU}-accelerated classical trajectory calculation direct simulation {Monte Carlo} applied to shock waves},
  journal = {Journal of Computational Physics}, volume = {247}, pages = {153--167}, year = {2013},
  doi     = {10.1016/j.jcp.2013.03.060}, note = {Not opened; the thesis was read instead}
}
@inproceedings{Norman2013AIAA,
  author    = {Norman, Paul and Schwartzentruber, Thomas},
  title     = {Classical trajectory calculation direct simulation {Monte Carlo}: {GPU} acceleration and three body collisions},
  booktitle = {51st AIAA Aerospace Sciences Meeting}, year = {2013}, doi = {10.2514/6.2013-1200}, note = {Record only}
}
@phdthesis{NormanThesis2013,
  author = {Norman, Paul Erik},
  title  = {Atomistic Simulation of Non-Equilibrium Phenomena in Hypersonic Flows},
  school = {University of Minnesota}, year = {2013}, url = {https://hdl.handle.net/11299/159006},
  note   = {Read partly: Chapter 5 and Appendix A. Title page checked}
}
@phdthesis{GroverThesis2018,
  author = {Grover, Maninder S.},
  title  = {Direct Molecular Simulation of Nitrogen and Oxygen at Hypersonic Conditions},
  school = {University of Minnesota}, year = {2018}, url = {https://hdl.handle.net/11299/200182},
  note   = {Read partly: Chapter 3. Title page checked}
}
@phdthesis{GeistfeldThesis2023,
  author = {Geistfeld, Eric C.},
  title  = {Atomistic Simulations of High Temperature Air Chemistry Including Three-Body Collisions and Recombination},
  school = {University of Minnesota}, year = {2023}, url = {https://hdl.handle.net/11299/264306},
  note   = {Skimmed. Title page checked}
}
@mastersthesis{Gentile2015,
  author = {Gentile, Federico},
  title  = {Simulazioni di gasdinamica molecolare su {GPU}: applicazioni ed analisi prestazionali},
  school = {Politecnico di Milano}, year = {2015}, note = {In Italian, skimmed. Title page checked; academic year 2014--2015}
}
@article{Bruno2015,
  author  = {Bruno, Domenico and Frezzotti, Aldo and Ghiroldi, Gian Pietro},
  title   = {Oxygen transport properties estimation by classical trajectory--direct simulation {Monte Carlo}},
  journal = {Physics of Fluids}, volume = {27}, number = {5}, pages = {057101}, year = {2015},
  doi     = {10.1063/1.4921157}, note = {Read partly: Section III}
}
@article{Schwartzentruber2018,
  author  = {Schwartzentruber, Thomas E. and Grover, Maninder S. and Valentini, Paolo},
  title   = {Direct molecular simulation of nonequilibrium dilute gases},
  journal = {Journal of Thermophysics and Heat Transfer}, volume = {32}, number = {4}, pages = {892--903}, year = {2018},
  doi     = {10.2514/1.T5188}, note = {Record only}
}
@article{Valentini2021,
  author  = {Valentini, Paolo and Grover, Maninder S. and Bisek, Nicholas and Verhoff, Ashley},
  title   = {Molecular simulation of flows in thermochemical non-equilibrium around a cylinder using {ab initio} potential energy surfaces for {N2 + N} and {N2 + N2} interactions},
  journal = {Physics of Fluids}, volume = {33}, number = {9}, pages = {096108}, year = {2021},
  doi     = {10.1063/5.0064834}, note = {Abstract only}
}
@article{Valentini2024,
  author  = {Valentini, Paolo and Grover, Maninder S. and Bisek, Nicholas J.},
  title   = {Toward {ab initio} molecular simulation of reacting air: {Mach} 15 air flow over a blunt wedge},
  journal = {Journal of Fluid Mechanics}, volume = {997}, pages = {A27}, year = {2024},
  doi     = {10.1017/jfm.2024.772}, note = {Record only}
}
@article{DaultryBall2026,
  author  = {Daultry Ball, Nicholas and MacArt, Jonathan F. and Sirignano, Justin},
  title   = {Online optimisation of machine learning collision models to accelerate direct molecular simulation of rarefied gas flows},
  journal = {Journal of Computational Physics}, volume = {549}, pages = {114601}, year = {2026},
  doi     = {10.1016/j.jcp.2025.114601}, note = {Read partly as arXiv:2411.13423 (2024)}
}
@misc{DaultryBall2026b,
  author = {Daultry Ball, Nicholas and MacArt, Jonathan and Sirignano, Justin},
  title  = {Online learning of deep probabilistic collision models for direct molecular simulation of rarefied gas flows},
  year   = {2026}, eprint = {2612.22759}, archiveprefix = {arXiv},
  note   = {Read partly. Checked against arXiv}
}
@misc{ShojaSani2026,
  author = {Shoja Sani, Ahmad and Roohi, Ehsan and Stefanov, Stefan},
  title  = {Resolving cryogenic and hypersonic rarefied flows via deep learning-accelerated {Lennard-Jones DSMC}},
  year   = {2026}, eprint = {2602.13601}, archiveprefix = {arXiv},
  note   = {Read partly. Checked against arXiv}
}
@misc{Roohi2026,
  author = {Roohi, Ehsan and Shoja-Sani, Ahmad and Stefanov, Stefan},
  title  = {Physics constrained neural collision operators for variable hard sphere surrogates and {ab initio} angle prediction in direct simulation {Monte Carlo}},
  year   = {2026}, eprint = {2602.21244}, archiveprefix = {arXiv},
  note   = {Read partly. Checked against arXiv}
}

% ---------- histories of unequal length, outside gas dynamics ----------
@article{Brown1984,
  author  = {Brown, Forrest B. and Martin, William R.},
  title   = {{Monte Carlo} methods for radiation transport analysis on vector computers},
  journal = {Progress in Nuclear Energy}, volume = {14}, number = {3}, pages = {269--299}, year = {1984},
  doi     = {10.1016/0149-1970(84)90024-6}, note = {Record only}
}
@article{Hamilton2018,
  author  = {Hamilton, Steven P. and Slattery, Stuart R. and Evans, Thomas M.},
  title   = {Multigroup {Monte Carlo} on {GPUs}: comparison of history- and event-based algorithms},
  journal = {Annals of Nuclear Energy}, volume = {113}, pages = {506--518}, year = {2018},
  doi     = {10.1016/j.anucene.2017.11.032}, note = {Read partly: Algorithm 4, OSTI 1414707}
}
@article{vanAntwerpen2011,
  author  = {van Antwerpen, Dietger},
  title   = {Improving {SIMD} efficiency for parallel {Monte Carlo} light transport on the {GPU}},
  journal = {Proceedings of the ACM SIGGRAPH Symposium on High Performance Graphics}, pages = {41--50}, year = {2011},
  doi     = {10.1145/2018323.2018330}, note = {Abstract only}
}
@article{Wald2011,
  author  = {Wald, Ingo},
  title   = {Active thread compaction for {GPU} path tracing},
  journal = {Proceedings of the ACM SIGGRAPH Symposium on High Performance Graphics}, pages = {51--58}, year = {2011},
  doi     = {10.1145/2018323.2018331}, note = {Abstract only}
}
@incollection{Novak2011,
  author    = {Nov{\'a}k, Jan and Havran, Vlastimil and Dachsbacher, Carsten},
  title     = {Path regeneration for random walks},
  booktitle = {GPU Computing Gems Emerald Edition}, pages = {401--412}, year = {2011},
  doi       = {10.1016/B978-0-12-384988-5.00026-7}, note = {Record only}
}
@inproceedings{Laine2013,
  author    = {Laine, Samuli and Karras, Tero and Aila, Timo},
  title     = {Megakernels considered harmful: wavefront path tracing on {GPUs}},
  booktitle = {Proceedings of the 5th High-Performance Graphics Conference}, pages = {137--143}, year = {2013},
  doi       = {10.1145/2492045.2492060}, note = {Abstract only}
}
@article{Hegedus2021,
  author  = {Heged{\H{u}}s, Ferenc},
  title   = {Program package {MPGOS}: challenges and solutions during the integration of a large number of independent {ODE} systems using {GPUs}},
  journal = {Communications in Nonlinear Science and Numerical Simulation}, volume = {97}, pages = {105732}, year = {2021},
  doi     = {10.1016/j.cnsns.2021.105732}, note = {Record only; the related preprint arXiv:1810.03931 was read partly}
}
@misc{Chen2021Atos,
  author = {Chen, Yuxin and Brock, Benjamin and Porumbescu, Serban and Bulu{\c{c}}, Ayd{\i}n and Yelick, Katherine and Owens, John D.},
  title  = {{Atos}: a task-parallel {GPU} dynamic scheduling framework for dynamic irregular computations},
  year   = {2021}, eprint = {2112.00132}, archiveprefix = {arXiv},
  note   = {Abstract only. Checked against arXiv}
}

% ---------- several collision steps to a flight step ----------
@article{Ren2014,
  author  = {Ren, Wei and Liu, Hong and Jin, Shi},
  title   = {An asymptotic-preserving {Monte Carlo} method for the {Boltzmann} equation},
  journal = {Journal of Computational Physics}, volume = {276}, pages = {380--404}, year = {2014},
  doi     = {10.1016/j.jcp.2014.07.029}, note = {Read partly, in the authors' open copy}
}
@misc{Gallis2008,
  author = {Gallis, M. A. and Torczynski, J. R. and Rader, D. J. and Bird, G. A.},
  title  = {An improved-efficiency {DSMC} algorithm},
  year   = {2008}, howpublished = {SAND2008-2998C}, url = {https://www.osti.gov/servlets/purl/1145799},
  note   = {Read partly. Checked on the title page}
}
@article{Gallis2009,
  author  = {Gallis, M. A. and Torczynski, J. R. and Rader, D. J. and Bird, G. A.},
  title   = {Convergence behavior of a new {DSMC} algorithm},
  journal = {Journal of Computational Physics}, volume = {228}, number = {12}, pages = {4532--4548}, year = {2009},
  doi     = {10.1016/j.jcp.2009.03.021}, note = {Record only}
}
@phdthesis{Wishart2004,
  author = {Wishart, Stuart Jackson},
  title  = {A Parallel Solution Adaptive Implementation of the Direct Simulation {Monte Carlo} Method},
  school = {University of Sydney}, year = {2004}, url = {https://ses.library.usyd.edu.au/handle/2123/619},
  note   = {Snippet only: contents page as shown by a search. Not verified against the repository}
}
```
