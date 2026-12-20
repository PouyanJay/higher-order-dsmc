# Collision schemes and the time step: literature for the introduction

State of the search: 15 December 2026.

**How to read the marks.** Every source carries one of these marks, for what was read of it here:
`full` (read through), `part` (the sections named were read), `abstract` (only the abstract), `record` (only the bibliographic record), `second hand` (known only from what another source says of it).
Keys in square brackets are those of the BibTeX list in Section (e).
A sentence that starts with "Our reading" is an inference made here, not a statement of the source.

**Notation.** ζ is the collision fraction, the mean number of collisions of a particle in one step. Q(f, g) is the gas of particles that have just collided, one partner from f and one from g. f₀ is the gas at the start of the step, f₁ = Q(f₀, f₀), f₂ = Q(f₀, f₁), and so on (the terms of Wild's sum). M is the equilibrium (Maxwellian) gas. τ = 1 − exp(−ζ).

---

## (a) The answer to the main question

**Partly yes.** A Monte Carlo collision step of second order in time, built from two rounds of disjoint pairs with the particles sorted by how many collisions they carry, was published in 2001: it is Algorithm 4.4 of Pareschi and Russo [pareschi2001], with the same pair counts as H-DSMC of order 2. The version for any order, with the partner's history drawn evenly, was published in 2009 by Trazzi, Pareschi and Wennberg [trazzi2009]. Both close the sum with particles drawn from the equilibrium gas, and both use exponential weights. What was **not found** is a Monte Carlo step of order two or higher that (i) uses the Taylor polynomials of Wild's weights, (ii) draws nothing from equilibrium, (iii) gives the counts and the longest step in closed form for any order, and (iv) comes with a proof of its order and the constant. The only work found that sets out to do (i) to (iii) is the paper of 2012 that this work replaces [jahangiri2012], judged here by its abstract. Two older works come so near that they must be opened before any claim of being first: the "modified DSMC" of Ganjaei and Nourazar, 2009 [ganjaei2009], whose abstract describes a Taylor series, an extra term for second collisions and coefficients of second order in the step, and the stochastic computations of Ohwada, 1998 and 2000 [ohwada1998; ohwada2000]. Neither full text could be opened. So the rounds and the groups cannot be claimed as new. The weights, the absence of equilibrium sampling, the closed form for every order, the bound and the proof can be, worded narrowly, once those two are checked. One warning goes with this: at orders 2 and 3 a simpler scheme without equilibrium particles can be put together from plain Nanbu-Babovsky rounds (Section (c), "A simple rival"). It was not found in print for particles, but a reviewer can think of it.

---

## (b) The strands

### Strand 1. Foundations: who made the schemes, and what is proved

**Bird's method.** Bird simulated a gas relaxing by collisions in 1963 [bird1963, record]. His book of 1994 is the standard description of DSMC [bird1994, record]. The way of counting collisions used today, the no time counter (NTC), is credited to his paper in the proceedings of 1989 [bird1989, record] by the review of Roohi and Stefanov [roohi2016, part]. In this scheme a particle can collide several times in one step, each time with its newest velocity.

**Nanbu's method.** Nanbu derived in 1980 a rule for the velocity of a particle after a short time directly from the Boltzmann equation [nanbu1980, abstract]. Its time step is the forward Euler step of the collision equation, and each particle collides at most once in it. This is how Pareschi and Russo [pareschi2001, full] and Borghi and Pareschi [borghi2026, part] describe it. In Nanbu's form each particle changes alone, so momentum and energy hold only on average.

**Babovsky's form.** Babovsky made the collisions in pairs, so that momentum and energy hold exactly in every collision [babovsky1986, abstract]. This is the Nanbu-Babovsky scheme, and it is the scheme that H-DSMC of order 1 equals. A note on the record: Crossref lists H. Neunzert as a second author of this paper, while the papers that cite it name Babovsky alone. Check the title page before printing the reference.

**What is proved.**

| Who | What | Status |
|---|---|---|
| Babovsky and Illner 1989 [babovsky1989] | The particle measures of Nanbu's scheme converge weakly to the solution of the full Boltzmann equation, given a smooth solution and conditions on the cell, the step and the number of particles | abstract |
| Wagner 1992 [wagner1992] | Bird's scheme converges, as the number of particles grows, to the solution of an equation close to Boltzmann's, with the cells and the step still in it | record; content from Garcia and Wagner [garcia2000, full] |
| Borghi and Pareschi 2026 [borghi2026] | For Nanbu's scheme with bounded collision rates and Lipschitz collisions: distance to the solution at most a constant times the step plus a constant times the sampling error of independent particles. Also the first order time relaxed scheme, at fixed step | part (theorems read, proofs not) |

Two points in the last paper matter here. It states that the time error of Nanbu's scheme is of first order. It also *conjectures*, without proof, that its particle bound holds for the higher order time relaxed schemes, with any admissible weights. H-DSMC has the same form with other weights. Our reading: the same proof could close the gap that is still open for H-DSMC (many steps of a finite number of particles), but their scheme lets every particle pick its partner alone, whereas H-DSMC makes disjoint pairs, and that difference needs care.

Further background: Illner and Neunzert 1987 [illner1987, record], Ploss 1987 [ploss1987, record], and the book of Rjasanow and Wagner [rjasanow2005, record].

### Strand 2. The error of the time step

**Flight and collisions made in turn.** Every DSMC code moves the particles, then collides them. Bogomolov argued in 1988 that this splitting is of second order for DSMC [bogomolov1988, record; content from garcia2000 and hokazono2003]. Ohwada disagreed in 1998: the usual splitting is of first order, and a second order scheme follows from integrating the equation along the path of a particle [ohwada1998, second hand]. His paper of 2000 tests this with and without particles [ohwada2000, abstract]. It also compares with a splitting whose *collision step* is of second order. That lowers the error, but the whole stays at first order, because the error of the splitting remains. **This matters for H-DSMC:** a better collision step alone does not raise the order of a whole flow step that moves and then collides. Bobylev and Ohwada explain the error of splitting for general equations [bobylev2001, record]. Hokazono, Kobayashi, Ohsawa and Ohwada tested it with particles in 2003. They found an error per step of second order, so first order overall, for the usual scheme, and one order better when the flight is cut into two halves around the collisions (Strang's splitting [strang1968, record]) [hokazono2003, abstract].

**What it does to the gas.** Alexander, Garcia and Alder gave the effect of the *cell size* on viscosity and heat conduction in 1998 [alexander1998, abstract], with an erratum in 2000 [alexander2000, record]. Hadjiconstantinou gave the effect of the *time step* in 2000: viscosity, heat conduction and self-diffusion are too large by a part that grows with the square of the step, about 5% at one mean collision time [hadjiconstantinou2000, part]. Garcia and Wagner checked this with particles in seven flows [garcia2000, full]. In all of them the error grew with the square of the step, and it agreed with the theory for weak gradients. It was about 20% larger in strong shear and 50% larger in a strong heat flow. At very long steps it levels off at the collisionless limit. Rader, Gallis, Torczynski and Wagner ran more than 700 cases of heat conduction in 2006 [rader2006, abstract]: second order in the step and in the cell, and the reciprocal of the number of particles per cell above about 30 particles. The same group then did transient flows [gallis2007, part].

**First or second order?** Both answers are in print. Our reading: they measure different things. Doing flight and collisions in turn is the same chain of operations as the symmetric form, started and stopped half a flight apart. So averages taken in the middle of the step show second order, and the velocity distribution at the end of a step shows first order. The paper should say which of the two it means.

**Which part of the error belongs to the collision step.** This is the part that H-DSMC is about, and the older literature already points at it. Garcia and Wagner note that the limit equation of Bird's scheme keeps the running time inside the collision term, while that of Nanbu's scheme freezes it at the start of the step, because a second collision is excluded. They therefore expect second order for Bird's scheme and only first order for Nanbu's. They conclude that the error of the time step seems closely tied to repeated collisions and that this deserves more study. **They did not run Nanbu's scheme.** An earlier note that says their tests showed it to be of first order is wrong: it is theory there, not measurement.

**Bird's collision step itself.** If the number of candidate pairs is drawn from a Poisson distribution, the collision step follows the collision process of the cell exactly, whatever the step. Roohi, Stefanov and Shoja-Sani write out this identity in 2026 [roohi2026, part]. If the number is rounded instead, as is common, a small error remains: for a cell with one pair it equals half the square of the expected number of collisions. So the statement "Bird's collision step has no time error" is true for the Poisson form. The paper should say which form its comparison used.

**A contradiction to know about.** Carrillo and others write in September 2026 that the Nanbu-Babovsky scheme *and* Bird's are both only of first order in time [carrillo2026, part]. This agrees with Hokazono and with the count of the splitting error, not with Garcia and Wagner.

**Newer work.** Galitzine and Boyd 2015 [galitzine2015, record], Karchani and Myong 2015 [karchani2015, record] and the review of Myong and others 2019 [myong2019, record] study the convergence of DSMC. Garcia wrote a short perspective in 2025 [garcia2025, part]. Rjasanow and Wagner showed, for a heated gas of inelastic particles, that the simple splitting is of first order, Strang's of second, and that a scheme without splitting has no time error at all and is far more efficient [rjasanow2007, abstract]. Stefanov 2011 uses Strang's splitting to reach second order with very few particles per cell [stefanov2011, abstract]. Yang and Zhang 2026 analyse the errors of the step and of the cell in DSMC and correct for both [yang2026, second hand], as one sentence in the review of Guo and Xu says [guo2026, part].

### Strand 3. Wild's sum and the time relaxed methods

**The sum.** Wild wrote the solution of the collision equation in 1951 as a sum over the number of collisions behind a particle, with weights exp(−ζ)(1 − exp(−ζ))ʲ [wild1951, record; content from pareschi2001, carlen2002]. McKean read it as a random walk on trees of collisions [mckean1966, record]. Carlen, Carvalho and Gabetta bounded the error made when the sum is cut after a given number of collisions [carlen2000, abstract; carlen2004, record]. Fournier extended the sum, and a recursive simulation of it, to rates that depend on the speed, and judged the algorithm not efficient in practice [fournier2019, abstract and part].

**The time relaxed schemes.** Gabetta, Pareschi and Toscani turned the cut sum into a numerical scheme in 1997 [gabetta1997, abstract]. They keep the first terms and give the rest of the weight to the equilibrium gas. The scheme is stable for any step and becomes the Euler equations of fluid flow when collisions are very frequent. Pareschi and Caflisch made a Monte Carlo version in 1999 [pareschi1999, record; content from pareschi2001]. Pareschi and Russo made the time relaxed Monte Carlo methods (TRMC) in 2000 and 2001 [pareschi2000, full; pareschi2001, full], with lecture notes [pareschi2001lectures, part].

**What exactly is in Pareschi and Russo 2001.** This paper had not been opened before and decides most of the question.

- The scheme of order m is (1 − τ) Σₖ τᵏ fₖ + τᵐ⁺¹ M, with k from 0 to m. The order is stated, with a reference, not proved.
- They then allow *any* nonnegative weights Aₖ that satisfy three conditions: consistency for short steps, a sum of one, and the equilibrium limit for long steps. They say twice that the best choice of the weights is an open problem.
- **Algorithm 4.4, order 2, is a two-round scheme.** With N particles, the first round makes N A₁/2 + N A₂/4 disjoint pairs. In the second round the particles of N A₂/4 of these pairs collide again, each with a particle that has not collided yet. Then N A₃ particles are replaced by equilibrium particles.
- These counts are the counts of H-DSMC of order 2, with its a₁ and a₂ in the place of A₁ and A₂. H-DSMC of order 2 is therefore this algorithm with A₃ = 0 and Taylor weights.
- The weights of H-DSMC satisfy the first two conditions and not the third. They are nonnegative only for ζ up to 2/(m + 1), where those of TRMC are so for every step.
- For order 3 they give the formula and leave out the Monte Carlo details. They test orders 1 to 3 on the Kac equation, on Maxwell molecules in two dimensions and on a shock at Mach 3.
- What they call DSMC is the Nanbu-Babovsky scheme. Bird's scheme, with repeated collisions, is not compared.

**Any order.** Pareschi and Wennberg gave a recursive Monte Carlo method for Wild's sum in 2001 [pareschiwennberg2001, abstract]. Trazzi, Pareschi and Wennberg completed it in 2009 [trazzi2009, full in the arXiv version]. Their Algorithms 4.1 to 4.6 split the particles into sets by the number of collisions j behind them. A particle with j collisions is made by drawing k evenly from 0 to j − 1 and colliding one particle with k collisions and one with j − 1 − k. The unused partner is kept, so momentum and energy hold exactly. Particles beyond the deepest set are made equilibrium particles. The depth can be large, and then the authors expect no error in time, as for Bird's scheme. They work from the top of the tree down, one particle at a time, and note that the algorithms of 2001 do not carry over directly to a large depth. H-DSMC works from the bottom up, in m rounds whose sizes are known beforehand.

**Weights other than Wild's.** Carlen and Salvarani took up the open problem for the Kac equation in 2002 [carlen2002, part]. With f₀, f₁ and M they choose the three weights so that two chosen modes of the gas are exact, and these weights do not depend on the starting gas. They keep the equilibrium term.

**A scheme without the equilibrium term exists, on a grid.** Filbet and Russo use in 2003 what they call a non-AP time relaxed scheme of second order: A₀ f₀ + A₁ f₁ + A₂ f₂, with no equilibrium part [filbet2003, part; filbet2004, part]. It is deterministic, for a spectral solver of the Boltzmann equation. The weights are not written out. **This is the nearest published formula to H-DSMC of order 2.** It has no particles, no higher order and no positivity limit.

**Exponential Runge-Kutta methods.** Dimarco and Pareschi extended the time relaxed schemes to exponential Runge-Kutta methods in 2011 [dimarco2011, part]. They ran orders 1, 2 and 3 *with Monte Carlo collisions* for a relaxing gas and report the expected order for each. They also remark that any step which is a weighted mean of gases can be made by the Monte Carlo rules of TRMC. Their schemes have an equilibrium part. They note that classical schemes of this kind without it lose the fluid limit, and for that reason leave them. Follow-ups: Li and Pareschi 2014 [li2014, record], which is deterministic, and Hu and Shu 2019 [hu2019, part], which names DSMC as a possible collision solver inside a second order scheme. The review of Dimarco and Pareschi 2014 [dimarco2014, part, searched by keyword] has no Monte Carlo collision step of higher order without equilibrium.

**Other relatives with an equilibrium part.** Ren, Liu and Jin 2014 made an asymptotic preserving DSMC of first order and compared it with TRMC of order 2 [ren2014, part]. Zhang, Liu and Jin extended it to mixtures [zhang2016, record]. Fei changed TRMC in 2023 so that it keeps the Navier-Stokes limit and not only Euler's [fei2023, second hand], and extended it to mixtures in 2025 with first and second order forms [fei2025, part]. Russo and others compared TRMC with the majorant frequency scheme in 2005 [russo2005a, abstract; russo2005b, abstract]. Pareschi and Trazzi applied TRMC to flow past a body in 2005 [pareschi2005, abstract]. Eskandari and Nourazar proposed a "modified TRMC" in 2018 and 2024 [eskandari2018b, part; eskandari2024, part]. Our reading of their formulas: as the step goes to zero the weight of f₂ is two thirds of what second order needs, and the missing part is given to f₀, so the scheme is formally of first order. Check this before printing it.

**State of the field in late 2026.** Carrillo and others, among them specialists of these schemes, write that a Monte Carlo collision step of second order could be had from TRMC, and name no other way [carrillo2026, part]. This supports the statement that no scheme like H-DSMC is in common knowledge. It is not proof that none exists.

### Strand 4. Choosing partners and repeated collisions

**Ways of counting.** Koura introduced the null collision technique into DSMC in 1986 [koura1986, abstract]. Ivanov and Rogasinsky gave the majorant frequency scheme, which draws the times between collisions from the largest possible rate [ivanov1988, record; content from roohi2016]. Rjasanow and Wagner analysed the counting procedures [rjasanow1998, record]. With few particles in a cell the differences between these matter. With many they vanish.

**Bernoulli trials.** Belotserkovskii and Yanitskii built collision schemes in 1975 from the process of a finite number of particles instead of from the Boltzmann equation [belotserkovskii1975, record; content from roohi2016]. Each pair is tried once per step. Stefanov reduced the cost from the square of the number of particles to the number itself, the simplified Bernoulli trials (SBT) [stefanov2011, abstract]. Later forms are the generalized scheme [roohi2018, record], the symmetrized one [taheri2022, abstract] and both together [javani2024, record]. In all of them one *pair* cannot collide twice in a step, but one *particle* can collide several times with different partners. The trials follow one another, so the pairs are not independent of each other.

**Why repeated pairs are a problem.** NTC can pick the same pair again before either particle has met another. With few particles this spoils the collision process [roohi2016, part; akhlaghi2018, record]. Roohi and Stefanov also show that simply forbidding it changes the rates when the cell is small. A scheme of disjoint pairs, such as Nanbu-Babovsky or one round of H-DSMC, has no repeated pair within a round. Across rounds it can.

**The newest paper.** Roohi, Stefanov and Shoja-Sani, November 2026 [roohi2026, part]. With two particles in a cell the first collision wipes out the stress of the pair on average, so what counts is the chance of *no* collision in the step. SBT has this chance as 1 − x, the exact value is exp(−x). They repair it with exponential chances and, for more particles, with several collisions per trial and partners drawn by their rates. They write down what second order in the step would need and say that their variants do not all have it. They propose no scheme of higher order. Two lessons for this work. The chance of no collision in H-DSMC is the Taylor polynomial of exp(−ζ), so its error there is of order m + 1. And cells of few particles are a live subject, where the paper has to state its limits. Shoja-Sani and others 2026 replace the fixed upper bound of NTC [shojasani2026, abstract].

**Nearest partners.** LeBeau, Jacikas and Lumpkin chose the nearest partner in 2003 [lebeau2003, record]. Bird's newer DSMC (DSMC07) does the same, forbids the last partner, and steps each cell by its own time [bird2009, abstract; gallis2009, record and the slides of the same title]. Goshayeshi, Roohi and Stefanov did it within Bernoulli trials [goshayeshi2015, record]. This is about *where* the partner is, not about the order in time.

**Pairs made all at once.** Baganoff and McDonald replaced the time counter by a test for each candidate pair, to suit vector and parallel computers [mcdonald1988, record; baganoff1990, abstract]. Dagum used the rule on the Connection Machine in 1988 [dagum1988, second hand, from the project's earlier notes], with particles paired as even and odd neighbours in a list, so that no particle is in two pairs. Our reading: that is one round, so it is of first order by the theory of Strand 2.

### Neighbouring fields searched for a counterexample

- **Plasmas.** Takizuka and Abe 1977 put every particle in one pair per step [takizuka1977, record]. Nanbu 1997 gathers many small deflections in one [nanbu1997, abstract]. Bobylev and Nanbu 2000 derive such rules from the Boltzmann equation, in the limit of a short step [bobylevnanbu2000, abstract]. Dimarco, Caflisch and Pareschi 2010 compare Bird and Nanbu forms and expect first order for both [dimarco2010, part]. *Higher order* has been reached for another kind of scheme, where each particle moves in a given background: Dimits and others 2013 [dimits2013, second hand, from rosin2014] and the multilevel method of Rosin and others 2014 [rosin2014, part]. These have no colliding pairs. Cohen and others 2010 warn that for plasmas noise can hide the gain of higher order [cohen2010, abstract].
- **Random batch methods.** Jin, Li and Liu 2020 [jin2020, record] reshuffle particles into small groups each step. Ju, Li and Yu 2026 apply this with pairs to the Boltzmann equation [ju2026, part]: each pair evolves exactly with its one partner over the whole step. Their analysis shows agreement to first order in the step only.
- **Chemical reactions and populations.** Higher order "tau-leaping" is the nearest idea outside kinetic theory [hu2011, abstract; anderson2012, abstract]. It jumps counts of molecules, not pairs of particles.
- **Extrapolation** of a Nanbu-type scheme from two step sizes: not found.

### Strand 5. Papers that cite the paper of 2012

Sources: OpenAlex and Semantic Scholar (eight each, the same eight), OpenCitations (five), Crossref (a count of six, without a list).

| Citing paper | What it took | Status |
|---|---|---|
| Düring, Jüngel and Trussardi 2017 [during2017], a kinetic model of markets | Unknown. The reference is in the journal version and not in the arXiv version | reference list only |
| Eskandari and Nourazar 2017 [eskandari2017], TRMC in a micro cavity | Not seen | record |
| Eskandari and Nourazar 2018 [eskandari2018a], TRMC at a nano plate | Not seen | record |
| Eskandari and Nourazar 2018 [eskandari2018b], modified TRMC | Only the splitting into flight and collisions, in a list of references | part |
| Eskandari and Nourazar 2024 [eskandari2024], modified TRMC | The same, and the diffuse wall | part |
| Li, Wu and Cui 2020 [li2020], a model of railway wheels | Not seen. An unrelated field | record |
| Lim, Zhu and Xu 2022 [lim2022], a gas kinetic scheme | One sentence: a DSMC of higher order was made by treating the collision term better in time | passage read |
| Bu, Li, Fang and Guo 2025 [bu2025], a gas kinetic scheme | Not seen | record |

**Nobody was found who used, tested, criticised or extended the scheme of 2012.** No correction or comment on it was found either. A search for the main idea in plain words returns the paper of 2012 first. A reviewer will therefore meet it at once.

Two papers *before* it belong here, since the paper of 2012 cites them and since they share authors or institute: the modified DSMC of 2009 [ganjaei2009] and 2010 [nourazar2010], and its use for mixtures in 2011 [nourazar2011]. See (c).

---

## (c) The nearest relatives and how H-DSMC differs

| Work | What it does | Order in time | What closes the sum | Independent rounds? | How H-DSMC differs |
|---|---|---|---|---|---|
| Nanbu 1980, Babovsky 1986 | f₀ and f₁ with weights 1 − ζ and ζ | 1 | nothing needed | yes, one | Same scheme at m = 1 |
| **Pareschi and Russo 2001, Algorithm 4.4** | f₀, f₁, f₂ and M, particles sorted by collisions | 2 | equilibrium particles, weight τ³ or τ⁴ | **yes, two, same counts** | No equilibrium particles. Taylor weights. Longest step 2/3 instead of none. Nearer the collision equation at short steps, no fluid limit at long ones |
| Pareschi and Russo 2001, orders 3 and up | Formula for any m, order 3 tested | m | equilibrium particles | details left out | Counts for every m are written out |
| **Trazzi, Pareschi and Wennberg 2009** | Any depth, partner's history drawn evenly, exact conservation | grows with the depth, no proof given | equilibrium particles beyond the depth | no, one tree after another | Rounds of known size. Fixed m. Proof |
| Carlen and Salvarani 2002 | Best weights for f₀, f₁, M | depends on the starting gas | equilibrium | not a particle scheme | Weights from the Taylor series, no M |
| **Filbet and Russo 2003** | A₀ f₀ + A₁ f₁ + A₂ f₂ on a grid | 2 | **nothing** | no particles | Particles, any order, weights and limits given |
| Dimarco and Pareschi 2011 | Exponential Runge-Kutta, run with Monte Carlo | 1, 2, 3, measured | equilibrium particles | as TRMC | No equilibrium particles, any order |
| **Ganjaei and Nourazar 2009, 2010** | "Modified DSMC": Taylor series of the collision equation, a term for second collisions, coefficients with a term of second order in the step | claimed better than DSMC | no equilibrium named in the abstract | unknown | **Unknown until the paper is read.** See below |
| **Ohwada 1998, 2000** | Second order along the path of a particle, on a grid and with particles. Compared in 2000 with a second order collision step | 2 | nothing named | unknown | See below |
| Eskandari and Nourazar 2018, 2024 | TRMC with changed weights | formally 1 (our reading) | equilibrium | as TRMC | Order kept |
| Bernoulli trials (SBT and later) | One test per pair, in sequence | 1 for the chance of no collision | nothing | no, sequential | Order m, rounds |
| Multilevel and higher order plasma schemes | Particles in a background | 1 (weak), higher in the strong sense | nothing | no pairs | Real pairs, conserves exactly |

### The two that are still open

**Modified DSMC, 2009.** The abstract says: a Taylor series gives the modified equation of the first order time step of the collision equation; a new term accounts for the second collision; the probabilities have a term of second order in the step. If that Taylor step is carried out correctly, the result is (1 − ζ + ζ²/2) f₀ + (ζ − 3ζ²/2) f₁ + ζ² f₂, which is H-DSMC of order 2. Whether the paper has these coefficients, and how it makes the pairs, could not be seen. Two of the authors of the 2011 application also signed the paper of 2012, so the text should be at hand. **Read it before writing any sentence with "first".** If the coefficients agree, the second order is theirs and the paper's own part begins at any order m, the limit 2/(m + 1), the counts, the proof and the parallel rounds.

**Ohwada, 1998 and 2000.** A set of lecture notes gives his scheme as the mean of the gas after the flight and of that gas after two plain Euler collision steps [narayan2009, part]. In a gas without flight this is Heun's method, f → ½ f + ½ S S f, where S is one Nanbu-Babovsky step. The abstract of 2000 speaks of computations with and without particles for hard spheres, and of a comparison with a collision step of second order. It does not say whether that step was made with particles. Garcia and Wagner, and Hokazono and others, describe his particle version as Strang's splitting. That would be a better splitting and not a better collision step. This is the more likely reading, but only the papers can settle it.

### A simple rival that a reviewer can think of

This was worked out here, and not found in print for particles.

**Looked for again on 19 December 2026.** The question: has a Runge-Kutta step of the collision equation, made of Nanbu steps on particles, been published?

- *With an equilibrium part: yes, in 2011.* Dimarco and Pareschi [dimarco2011; arXiv 1010.1472v1, Sections 2.1, 3 and 4 read by a reading session of this project, whose report is the source here] take an explicit Runge-Kutta method with nonnegative coefficients as the "underlying method" of an integrating factor scheme. Their Remark 1: convexity is what a Monte Carlo scheme needs, and the convex combination is sampled as in [pareschi2001]. Their Section 4: the schemes of the first order, of the second (midpoint) and of the third (Heun) "can be implemented using Monte Carlo strategies", and a relaxing gas is run with them for Maxwell molecules and hard spheres. Every one of these schemes carries the Maxwellian. Slides of Dimarco (Catania, February 2023, pages 14 to 16, read here) give the second order one: f* = e^{-L/2} f + (L/2) e^{-L/2} P(f,f)/mu + (rest) M, then f' = e^{-L} f + L e^{-L/2} P(f*,f*)/mu + (rest) M, with L the step in collision times. Our arithmetic from that formula: the share that comes from equilibrium is 0.4% at L = 0.5 and 2.6% at L = 1, and it grows as L^3/24. So this is the nearest published relative of the Runge-Kutta rounds: the same idea, with exponential shares, any step, and a small rest from equilibrium.
- *The same paper on the limit of the order.* After its Proposition 3: "there does not exist explicit methods of order greater than four" with positive weights (said as known, near citations of Kraaijevanger and of Maset and Zennaro). After its Proposition 5: "we are not using the bilinearity of P(f,f) which would lead to weaker constraints". So the door that `second/higher_rounds/` goes through (a quadratic equation asks for fewer conditions) is named there and, in what was read, not gone through. It has to be cited where the paper speaks of the orders 4 to 7.
- *Without an equilibrium part (plain Nanbu steps joined by Heun's or by Shu and Osher's rule): not found.* The 2011 paper has no plain Runge-Kutta step with particles. Lecture notes of Pareschi (IPAM, "Lecture 2: Monte Carlo simulation methods", searched by keyword) say that Nanbu's scheme "is always first order" and give no way up but the time relaxed one.
- *Queries* (web search unless said): "Runge-Kutta Monte Carlo collision step Boltzmann equation Nanbu Babovsky second order in time particles convex combination Euler steps"; "strong stability preserving Runge-Kutta Monte Carlo Boltzmann collision operator particles higher order in time DSMC"; "Nanbu Runge-Kutta Monte Carlo Boltzmann collision second order time discretization particles without Maxwellian Heun OR midpoint OR two-stage"; two on Ohwada 1998 and 2000; Crossref titles: "Runge-Kutta direct simulation Monte Carlo collision step second order time accuracy" and "second order time accurate Monte Carlo method Boltzmann equation Heun particles".
- *Not opened:* Ohwada 1998 and 2000 (the abstract of 2000 speaks of "a splitting method with a second-order collision step"; whether that step is made with particles is still not known); Ohwada's later paper on the time step error of DSMC (ResearchGate, not tried); the journal version of [dimarco2011] (only the first arXiv version was read); Borghi and Pareschi on the convergence of Nanbu's schemes (a lead from one result, not opened); Yang and Zhang 2026; Iserles, Ramaswami and Sofroniou 1998 (sign-in page).
- *What may be said:* the Runge-Kutta rounds are a known idea in a plain form. "We did not find it written for particles" is true only of the form without equilibrium, within the sources above, and the 2011 paper has to be named beside it. No word of "new".

Two or three plain Nanbu-Babovsky steps, applied to random parts of the gas, also give second and third order without equilibrium particles:

- **Order 2 (Heun).** Put half of the particles aside. Make two Nanbu-Babovsky steps with the other half, with new pairs each time.
- **Order 3.** Put a third aside. Of the rest, let a quarter make two Nanbu-Babovsky steps. Then let all of the rest make one more.

Checked here with exact fractions:

- Both agree with H-DSMC of order 2 and 3 up to ζ² and ζ³.
- They need the same number of rounds and the same mean number of collisions, Nζ/2.
- **Near equilibrium they are not only close but equal.** There the collision equation is linear, and both give the same Taylor polynomial of the exact decay. So they have the same error in viscosity, heat conduction and diffusion as far as the collision step decides it.
- Their weights stay nonnegative up to ζ = 1, where H-DSMC stops at 2/3 and 1/2.

These are the well known positive Runge-Kutta methods of second and third order [gottlieb2001, part]. The same source reports a proof that no fourth order method with four stages has only nonnegative coefficients. So this route ends at order 3 when the number of rounds equals the order, and H-DSMC does not.

*Corrected on 19 December 2026.* That proof is for an equation of any form. The collision equation is quadratic, and for it this route goes on: rounds with nonnegative shares were found at the orders 4, 5 and 6, with as many rounds as the order, and at the order 7 there are none (an argument, read by a separate session; see `plan.md`, Section 2, and `second/higher_rounds/`). So the sentence above does not hold for our equation, and the reason below, "orders 4 and up", is to be read as "orders 7 and up, and one closed form for all".

A second rival is Wild's sum cut at fₘ, with all the weight that is left given to fₘ: (1 − τ)(f₀ + τ f₁ + … + τᵐ⁻¹ fₘ₋₁) + τᵐ fₘ. Our reading: its error in one step is at most 2τᵐ⁺¹ in total weight, so it is of order m. It needs no equilibrium, and its weights are nonnegative for *every* step. It has the form that Filbet and Russo use. Near equilibrium its error was compared for a quantity that one collision halves on average, the case of the stress in Maxwell molecules with even scattering. At ζ = 1/2 it is 2 times that of H-DSMC at order 2, and 8 times at order 3. For a quantity that one collision reduces to a quarter, it is smaller at order 2 and about the same at order 3.

The paper should say why Taylor weights are chosen over these. What holds up, from the checks above: against Runge-Kutta rounds, the reason is orders 4 and up and one closed form for all, not accuracy or cost at orders 2 and 3. Against the cut sum with its last weight raised, the reasons are the smaller error in the stress and a mean number of collisions that is exactly Nζ/2. A reviewer may ask for the Runge-Kutta rounds as a comparison.

### What the paper can and cannot say

| Sentence | Verdict |
|---|---|
| "The first scheme of its kind" | Not safe |
| "The first Monte Carlo collision step of higher order" | **False.** TRMC, 2001, and exponential Runge-Kutta Monte Carlo, 2011 |
| "The idea: sort the particles by how many collisions they carry, and collide them in rounds" | **Not new.** Credit Pareschi and Russo 2001 and Trazzi and others 2009 |
| "Earlier schemes of higher order replace the collisions left out by an equilibrium gas. H-DSMC replaces them by nothing" | Holds for every *particle* scheme read here. For grids, cite Filbet and Russo |
| "To our knowledge no particle scheme of any order m with polynomial weights, closed counts and a proved order has been published" | Holds for what was read, once the papers of 2009 and of Ohwada are checked, and with the paper of 2012 named |
| "The choice of the weights was left open by Pareschi and Russo" | True, they say so twice. A good opening for the introduction |
| "The whole step, flight and collisions, is of order m" | Not safe. With plain splitting Ohwada and Hokazono find first order, Garcia and Wagner second, whatever the collision step |
| "Nanbu's scheme is of first order" | True. Cite Garcia and Wagner for the theory and Borghi and Pareschi for the proof. Not for a measurement |

---

## (d) What could not be opened

**Now open, of the three that nobody had opened.**

- Pareschi and Russo 2001: the preprint is on the page of one of its authors (dmi.unict.it, the file trmc.ps.gz). Read in full. Page and equation numbers differ from the journal.
- Garcia and Wagner 2000: on the page of one of its authors (algarcia.org/Pubs/dtError00.pdf). Read in full.
- Yang and Zhang 2026: **not opened.** The journal version is closed. The preprint is on SSRN, which refuses automated readers. No copy on arXiv or on an author's page was found, and no abstract in any index. A person with a browser can download the SSRN preprint (doi 10.2139/ssrn.5388713) without cost.

**Wanted most, in this order.**

1. Ganjaei and Nourazar 2009, J. Mech. Sci. Technol. 23, 2861 [ganjaei2009]. Decides who was first at second order.
2. Ohwada 2000, Transp. Theory Stat. Phys. 29, 495 [ohwada2000], and Ohwada 1998 [ohwada1998]. Is the particle version a second order *collision* step?
3. Yang and Zhang 2026 [yang2026].
4. Pareschi and Wennberg 2001 [pareschiwennberg2001]. The first recursive method.
5. Pareschi and Caflisch 1999 [pareschi1999].
6. Hokazono and others 2003 [hokazono2003]. A copy on ResearchGate refuses automated readers.

**Also closed, and cited here only from abstracts or records:** Nanbu 1980, Babovsky 1986, Babovsky and Illner 1989, Wagner 1992, Bogomolov 1988, Galitzine and Boyd 2015, Karchani and Myong 2015, Ivanov and Rogasinsky 1988, Akhlaghi and others 2018, Fei 2023, the four citing papers marked "record" in Strand 5, and the journal text of Düring and others 2017.

**Limits of the search.** Indexes used: OpenAlex, Crossref, Semantic Scholar, arXiv and a general web search. All 127 papers that cite Pareschi and Russo 2001 were looked through by title, and so were the papers that cite Trazzi 2009, Pareschi and Wennberg 2001, Pareschi and Russo 2000, Carlen and Salvarani 2002 and the modified DSMC. Work in Russian, Japanese and Chinese, theses, and conference papers without an abstract are poorly covered.

---

## (e) BibTeX

Titles, authors, volumes, pages and years were checked against Crossref unless a note says otherwise.

```bibtex
@article{akhlaghi2018,
  author  = {Akhlaghi, Hassan and Roohi, Ehsan and Stefanov, Stefan},
  title   = {On the consequences of successively repeated collisions in no-time-counter collision scheme in {DSMC}},
  journal = {Computers \& Fluids},
  volume  = {161},
  pages   = {23--32},
  year    = {2018},
  doi     = {10.1016/j.compfluid.2017.11.005}
}

@article{alexander1998,
  author  = {Alexander, Francis J. and Garcia, Alejandro L. and Alder, Berni J.},
  title   = {Cell size dependence of transport coefficients in stochastic particle algorithms},
  journal = {Physics of Fluids},
  volume  = {10},
  number  = {6},
  pages   = {1540--1542},
  year    = {1998},
  doi     = {10.1063/1.869674}
}

@article{alexander2000,
  author  = {Alexander, Francis J. and Garcia, Alejandro L. and Alder, Berni J.},
  title   = {Erratum: Cell size dependence of transport coefficients in stochastic particle algorithms},
  journal = {Physics of Fluids},
  volume  = {12},
  number  = {3},
  pages   = {731},
  year    = {2000},
  doi     = {10.1063/1.870278}
}

@article{anderson2012,
  author  = {Anderson, David F. and Koyama, Masanori},
  title   = {Weak Error Analysis of Numerical Methods for Stochastic Models of Population Processes},
  journal = {Multiscale Modeling \& Simulation},
  volume  = {10},
  number  = {4},
  pages   = {1493--1524},
  year    = {2012},
  doi     = {10.1137/110849699}
}

@article{babovsky1986,
  author  = {Babovsky, H. and Neunzert, H.},
  title   = {On a simulation scheme for the {Boltzmann} equation},
  journal = {Mathematical Methods in the Applied Sciences},
  volume  = {8},
  number  = {1},
  pages   = {223--233},
  year    = {1986},
  doi     = {10.1002/mma.1670080114},
  note    = {Crossref lists H. Neunzert as second author; papers that cite it name Babovsky alone. Check the title page}
}

@article{babovsky1989,
  author  = {Babovsky, Hans and Illner, Reinhard},
  title   = {A Convergence Proof for {Nanbu}'s Simulation Method for the Full {Boltzmann} Equation},
  journal = {SIAM Journal on Numerical Analysis},
  volume  = {26},
  number  = {1},
  pages   = {45--65},
  year    = {1989},
  doi     = {10.1137/0726004}
}

@article{baganoff1990,
  author  = {Baganoff, D. and McDonald, J. D.},
  title   = {A collision-selection rule for a particle simulation method suited to vector computers},
  journal = {Physics of Fluids A: Fluid Dynamics},
  volume  = {2},
  number  = {7},
  pages   = {1248--1259},
  year    = {1990},
  doi     = {10.1063/1.857625}
}

@article{belotserkovskii1975,
  author  = {Belotserkovskii, O.M. and Yanitskii, V.E.},
  title   = {The statistical particles-in-cells method for solving rarefied gas dynamics problems},
  journal = {USSR Computational Mathematics and Mathematical Physics},
  volume  = {15},
  number  = {5},
  pages   = {101--114},
  year    = {1975},
  doi     = {10.1016/0041-5553(75)90108-1}
}

@article{bird1963,
  author  = {Bird, G. A.},
  title   = {Approach to Translational Equilibrium in a Rigid Sphere Gas},
  journal = {The Physics of Fluids},
  volume  = {6},
  number  = {10},
  pages   = {1518--1519},
  year    = {1963},
  doi     = {10.1063/1.1710976}
}

@incollection{bird1989,
  author    = {Bird, G. A.},
  title     = {Perception of numerical methods in rarefied gasdynamics},
  booktitle = {Rarefied Gas Dynamics: Theoretical and Computational Techniques},
  editor    = {Muntz, E. P. and Weaver, D. P. and Campbell, D. H.},
  publisher = {AIAA}, pages = {211--226}, year = {1989},
  doi       = {10.2514/5.9781600865923.0211.0226},
  note      = {Author and editors from the reference list of roohi2016; Crossref gives neither}
}

@book{bird1994,
  author    = {Bird, G. A.},
  title     = {Molecular Gas Dynamics and the Direct Simulation of Gas Flows},
  publisher = {Clarendon Press}, address = {Oxford}, year = {1994},
  doi       = {10.1093/oso/9780198561958.001.0001}
}

@article{bird2009,
  author  = {Bird, G. A. and Gallis, M. A. and Torczynski, J. R. and Rader, D. J.},
  title   = {Accuracy and efficiency of the sophisticated direct simulation {Monte Carlo} algorithm for simulating noncontinuum gas flows},
  journal = {Physics of Fluids},
  volume  = {21},
  number  = {1},
  pages   = {017103},
  year    = {2009},
  doi     = {10.1063/1.3067865}
}

@article{bobylev2001,
  author  = {Bobylev, A.V. and Ohwada, T.},
  title   = {The error of the splitting scheme for solving evolutionary equations},
  journal = {Applied Mathematics Letters},
  volume  = {14},
  number  = {1},
  pages   = {45--48},
  year    = {2001},
  doi     = {10.1016/s0893-9659(00)00110-5}
}

@article{bobylevnanbu2000,
  author  = {Bobylev, A. V. and Nanbu, K.},
  title   = {Theory of collision algorithms for gases and plasmas based on the {Boltzmann} equation and the {Landau}-{Fokker-Planck} equation},
  journal = {Physical Review E},
  volume  = {61},
  number  = {4},
  pages   = {4576--4586},
  year    = {2000},
  doi     = {10.1103/physreve.61.4576}
}

@article{bogomolov1988,
  author  = {Bogomolov, S.V.},
  title   = {Convergence of the total-approximation method for the {Boltzmann} equation},
  journal = {USSR Computational Mathematics and Mathematical Physics},
  volume  = {28},
  number  = {1},
  pages   = {79--84},
  year    = {1988},
  doi     = {10.1016/0041-5553(88)90220-0}
}

@article{borghi2026,
  author  = {Borghi, Giacomo and Pareschi, Lorenzo},
  title   = {{Wasserstein} Convergence Rates for Stochastic Particle Approximation of {Boltzmann} Models},
  journal = {SIAM Journal on Numerical Analysis},
  volume  = {64},
  number  = {2},
  pages   = {485--509},
  year    = {2026},
  doi     = {10.1137/25m1751347},
  note    = {arXiv:2504.10091}
}

@article{bu2025,
  author  = {Bu, Jiaqi and Li, Weidong and Fang, Ming and Guo, Zhaoli},
  title   = {High order discrete unified gas kinetic scheme with multi-moment constrained conservative semi-Lagrangian reconstruction},
  journal = {Journal of Computational Physics},
  volume  = {539},
  pages   = {114206},
  year    = {2025},
  doi     = {10.1016/j.jcp.2025.114206}
}

@article{carlen2000,
  author  = {Carlen, E. A. and Carvalho, M. C. and Gabetta, E.},
  title   = {Central limit theorem for {Maxwellian} molecules and truncation of the {Wild} expansion},
  journal = {Communications on Pure and Applied Mathematics},
  volume  = {53},
  number  = {3},
  pages   = {370--397},
  year    = {2000},
  doi     = {10.1002/(sici)1097-0312(200003)53:3<370::aid-cpa4>3.0.co;2-0}
}

@article{carlen2002,
  author  = {Carlen, Eric A. and Salvarani, Francesco},
  title   = {On the Optimal Choice of Coefficients in a Truncated {Wild} Sum and Approximate Solutions for the {Kac} Equation},
  journal = {Journal of Statistical Physics},
  volume  = {109},
  number  = {1--2},
  pages   = {261--277},
  year    = {2002},
  doi     = {10.1023/a:1019943813176}
}

@article{carlen2004,
  author  = {Carlen, E.A. and Carvalho, M.C. and Gabetta, E.},
  title   = {On the relation between rates of relaxation and convergence of {Wild} sums for solutions of the {Kac} equation},
  journal = {Journal of Functional Analysis},
  volume  = {220},
  number  = {2},
  pages   = {362--387},
  year    = {2005},
  doi     = {10.1016/j.jfa.2004.06.011},
  note    = {Crossref gives 2005 as the year of issue}
}

@misc{carrillo2026,
  author = {Carrillo, Jos{\'e} A. and Farrell, Patrick E. and Medaglia, Andrea and Zerbinati, Umberto},
  title  = {A kinetic theory approach to ordered fluids: Direct simulation {Monte Carlo} methods},
  year   = {2026}, eprint = {2609.31072}, archivePrefix = {arXiv}
}

@article{cohen2010,
  author  = {Cohen, Bruce I. and Dimits, Andris M. and Friedman, Alex and Caflisch, Russel E.},
  title   = {Time-Step Considerations in Particle Simulation Algorithms for {Coulomb} Collisions in Plasmas},
  journal = {IEEE Transactions on Plasma Science},
  volume  = {38},
  number  = {9},
  pages   = {2394--2406},
  year    = {2010},
  doi     = {10.1109/tps.2010.2049589}
}

@techreport{dagum1988,
  author      = {Dagum, Leonardo},
  title       = {Implementation of a hypersonic rarefied flow particle simulation on the {Connection Machine}},
  institution = {Research Institute for Advanced Computer Science, NASA Ames Research Center},
  number      = {NASA-CR-185428, RIACS-TR-88.46}, year = {1988},
  note        = {Checked against the NASA Technical Reports Server, record 19890016584; the institution is from the report number}
}

@article{dimarco2010,
  author  = {Dimarco, Giacomo and Caflisch, Russel and Pareschi, Lorenzo},
  title   = {Direct simulation {Monte Carlo} schemes for {Coulomb} interactions in plasmas},
  journal = {Communications in Applied and Industrial Mathematics},
  volume  = {1}, number = {1}, pages = {72--91}, year = {2010},
  doi     = {10.1685/2010CAIM498},
  note    = {arXiv:1010.0108. Checked against OpenAlex; the DOI is not in Crossref}
}

@article{dimarco2011,
  author  = {Dimarco, Giacomo and Pareschi, Lorenzo},
  title   = {Exponential {Runge--Kutta} Methods for Stiff Kinetic Equations},
  journal = {SIAM Journal on Numerical Analysis},
  volume  = {49},
  number  = {5},
  pages   = {2057--2077},
  year    = {2011},
  doi     = {10.1137/100811052},
  note    = {arXiv:1010.1472}
}

@article{dimarco2014,
  author  = {Dimarco, G. and Pareschi, L.},
  title   = {Numerical methods for kinetic equations},
  journal = {Acta Numerica},
  volume  = {23},
  pages   = {369--520},
  year    = {2014},
  doi     = {10.1017/s0962492914000063}
}

@article{dimits2013,
  author  = {Dimits, A.M. and Cohen, B.I. and Caflisch, R.E. and Rosin, M.S. and Ricketson, L.F.},
  title   = {Higher-order time integration of {Coulomb} collisions in a plasma using {Langevin} equations},
  journal = {Journal of Computational Physics},
  volume  = {242},
  pages   = {561--580},
  year    = {2013},
  doi     = {10.1016/j.jcp.2013.01.038}
}

@article{during2017,
  author  = {D{\"u}ring, Bertram and J{\"u}ngel, Ansgar and Trussardi, Lara},
  title   = {A kinetic equation for economic value estimation with irrationality and herding},
  journal = {Kinetic \& Related Models},
  volume  = {10},
  number  = {1},
  pages   = {239--261},
  year    = {2017},
  doi     = {10.3934/krm.2017010}
}

@article{eskandari2017,
  author  = {Eskandari, M. and Nourazar, S.S.},
  title   = {On the time relaxed {Monte Carlo} computations for the lid-driven micro cavity flow},
  journal = {Journal of Computational Physics},
  volume  = {343},
  pages   = {355--367},
  year    = {2017},
  doi     = {10.1016/j.jcp.2017.03.017}
}

@article{eskandari2018a,
  author  = {Eskandari, M. and Nourazar, S.S.},
  title   = {On the time relaxed {Monte Carlo} computations for the flow over a flat nano-plate},
  journal = {Computers \& Fluids},
  volume  = {160},
  pages   = {219--229},
  year    = {2018},
  doi     = {10.1016/j.compfluid.2017.10.021}
}

@article{eskandari2018b,
  author  = {Eskandari, M. and Nourazar, S. S.},
  title   = {On the expedient solution of the {Boltzmann} equation by modified time relaxed {Monte Carlo} ({MTRMC}) method},
  journal = {Journal of Applied Fluid Mechanics},
  volume  = {11}, number = {3}, pages = {655--666}, year = {2018},
  doi     = {10.29252/jafm.11.03.28007}
}

@article{eskandari2024,
  author  = {Eskandari, Mehrdad and Nourazar, S. Salman},
  title   = {On an efficient solution of the {Boltzmann} equation using the modified time relaxed {Monte Carlo} ({MTRMC}) scheme},
  journal = {Journal of Applied Fluid Mechanics},
  volume  = {17}, number = {1}, pages = {261--272}, year = {2024},
  doi     = {10.47176/jafm.17.1.1922},
  note    = {Authors and pages from OpenAlex and the article}
}

@article{fei2023,
  author  = {Fei, Fei},
  title   = {A time-relaxed {Monte Carlo} method preserving the {Navier-Stokes} asymptotics},
  journal = {Journal of Computational Physics},
  volume  = {486},
  pages   = {112128},
  year    = {2023},
  doi     = {10.1016/j.jcp.2023.112128}
}

@article{fei2025,
  author  = {Fei, Fei},
  title   = {A {Navier-Stokes} asymptotic preserving direct simulation {Monte Carlo} method for multi-species gas flows},
  journal = {Journal of Computational Physics},
  volume  = {538},
  pages   = {114196},
  year    = {2025},
  doi     = {10.1016/j.jcp.2025.114196},
  note    = {arXiv:2410.20322}
}

@article{filbet2003,
  author  = {Filbet, Francis and Russo, Giovanni},
  title   = {High order numerical methods for the space non-homogeneous {Boltzmann} equation},
  journal = {Journal of Computational Physics},
  volume  = {186},
  number  = {2},
  pages   = {457--480},
  year    = {2003},
  doi     = {10.1016/s0021-9991(03)00065-2}
}

@incollection{filbet2004,
  author    = {Filbet, Francis and Russo, Giovanni},
  title     = {Accurate numerical methods for the {Boltzmann} equation},
  booktitle = {Modeling and Computational Methods for Kinetic Equations},
  series    = {Modeling and Simulation in Science, Engineering and Technology},
  publisher = {Birkh{\"a}user}, address = {Boston}, pages = {117--145}, year = {2004},
  doi       = {10.1007/978-0-8176-8200-2_4},
  note      = {The title of the book is not in the Crossref record and was not checked}
}

@article{fournier2019,
  author  = {Fournier, Nicolas},
  title   = {A recursive algorithm and a series expansion related to the homogeneous {Boltzmann} equation for hard potentials with angular cutoff},
  journal = {Kinetic \& Related Models},
  volume  = {12},
  number  = {3},
  pages   = {483--505},
  year    = {2019},
  doi     = {10.3934/krm.2019020},
  note    = {arXiv:1703.10874}
}

@article{gabetta1997,
  author  = {Gabetta, E. and Pareschi, L. and Toscani, G.},
  title   = {Relaxation Schemes for Nonlinear Kinetic Equations},
  journal = {SIAM Journal on Numerical Analysis},
  volume  = {34},
  number  = {6},
  pages   = {2168--2194},
  year    = {1997},
  doi     = {10.1137/s0036142995287768}
}

@article{galitzine2015,
  author  = {Galitzine, Cyril and Boyd, Iain D.},
  title   = {An analysis of the convergence of the direct simulation {Monte Carlo} method},
  journal = {Journal of Computational Physics},
  volume  = {289},
  pages   = {196--223},
  year    = {2015},
  doi     = {10.1016/j.jcp.2015.02.039}
}

@inproceedings{gallis2007,
  author    = {Gallis, M. A. and Torczynski, J. R. and Rader, D. J.},
  title     = {{DSMC} convergence behavior for transient flows},
  booktitle = {39th AIAA Thermophysics Conference}, year = {2007},
  doi       = {10.2514/6.2007-4258}
}

@article{gallis2009,
  author  = {Gallis, M.A. and Torczynski, J.R. and Rader, D.J. and Bird, G.A.},
  title   = {Convergence behavior of a new {DSMC} algorithm},
  journal = {Journal of Computational Physics},
  volume  = {228},
  number  = {12},
  pages   = {4532--4548},
  year    = {2009},
  doi     = {10.1016/j.jcp.2009.03.021}
}

@article{ganjaei2009,
  author  = {Ganjaei, A. A. and Nourazar, S. S.},
  title   = {A new algorithm for the simulation of the {Boltzmann} equation using the direct simulation {Monte-Carlo} method},
  journal = {Journal of Mechanical Science and Technology},
  volume  = {23},
  number  = {10},
  pages   = {2861--2870},
  year    = {2009},
  doi     = {10.1007/s12206-009-0803-8}
}

@article{garcia2000,
  author  = {Garcia, Alejandro L. and Wagner, Wolfgang},
  title   = {Time step truncation error in direct simulation {Monte Carlo}},
  journal = {Physics of Fluids},
  volume  = {12},
  number  = {10},
  pages   = {2621--2633},
  year    = {2000},
  doi     = {10.1063/1.1289691}
}

@misc{garcia2025,
  author = {Garcia, Alejandro L.},
  title  = {{DSMC}: A statistical mechanics perspective},
  year   = {2025}, eprint = {2501.07785}, archivePrefix = {arXiv}
}

@article{goshayeshi2015,
  author  = {Goshayeshi, Bijan and Roohi, Ehsan and Stefanov, Stefan},
  title   = {A novel simplified {Bernoulli} trials collision scheme in the direct simulation {Monte Carlo} with intelligence over particle distances},
  journal = {Physics of Fluids},
  volume  = {27},
  number  = {10},
  pages   = {107104},
  year    = {2015},
  doi     = {10.1063/1.4933251}
}

@article{gottlieb2001,
  author  = {Gottlieb, Sigal and Shu, Chi-Wang and Tadmor, Eitan},
  title   = {Strong Stability-Preserving High-Order Time Discretization Methods},
  journal = {SIAM Review},
  volume  = {43},
  number  = {1},
  pages   = {89--112},
  year    = {2001},
  doi     = {10.1137/s003614450036757x},
  note    = {Copy read: drum.lib.umd.edu}
}

@misc{guo2026,
  author = {Guo, Zhaoli and Xu, Kun},
  title  = {Multiscale kinetic methods for nonequilibrium flow and transport},
  year   = {2026}, eprint = {2609.24183}, archivePrefix = {arXiv}
}

@article{hadjiconstantinou2000,
  author  = {Hadjiconstantinou, Nicolas G.},
  title   = {Analysis of discretization in the direct simulation {Monte Carlo}},
  journal = {Physics of Fluids},
  volume  = {12},
  number  = {10},
  pages   = {2634--2638},
  year    = {2000},
  doi     = {10.1063/1.1289393}
}

@inproceedings{hokazono2003,
  author    = {Hokazono, T. and Kobayashi, S. and Ohsawa, T. and Ohwada, T.},
  title     = {On the time step error of the {DSMC}},
  booktitle = {Rarefied Gas Dynamics: 23rd International Symposium},
  series    = {AIP Conference Proceedings}, volume = {663}, pages = {390--397}, year = {2003},
  doi       = {10.1063/1.1581574},
  note      = {Crossref lists only the first author; the others from the reference list of gallis2007}
}

@article{hu2011,
  author  = {Hu, Yucheng and Li, Tiejun and Min, Bin},
  title   = {The weak convergence analysis of tau-leaping methods: revisited},
  journal = {Communications in Mathematical Sciences},
  volume  = {9},
  number  = {4},
  pages   = {965--996},
  year    = {2011},
  doi     = {10.4310/cms.2011.v9.n4.a2}
}

@article{hu2019,
  author  = {Hu, Jingwei and Shu, Ruiwen},
  title   = {A Second-Order Asymptotic-Preserving and Positivity-Preserving Exponential {Runge--Kutta} Method for a Class of Stiff Kinetic Equations},
  journal = {Multiscale Modeling \& Simulation},
  volume  = {17},
  number  = {4},
  pages   = {1123--1146},
  year    = {2019},
  doi     = {10.1137/18m1226774}
}

@article{illner1987,
  author  = {Illner, Reinhard and Neunzert, Helmut},
  title   = {On simulation methods for the {Boltzmann} equation},
  journal = {Transport Theory and Statistical Physics},
  volume  = {16},
  number  = {2--3},
  pages   = {141--154},
  year    = {1987},
  doi     = {10.1080/00411458708204655}
}

@article{ivanov1988,
  author  = {Ivanov, M.S. and Rogazinskii, S.V.},
  title   = {Comparative analysis of direct simulation algorithms in rarefied gas dynamics},
  journal = {USSR Computational Mathematics and Mathematical Physics},
  volume  = {28},
  number  = {4},
  pages   = {63--71},
  year    = {1988},
  doi     = {10.1016/0041-5553(88)90112-7}
}

@article{jahangiri2012,
  author  = {Jahangiri, Pouyan and Nejat, Amir and Samadi, Jila and Aboutalebi, Ali},
  title   = {A high-order {Monte Carlo} algorithm for the direct simulation of {Boltzmann} equation},
  journal = {Journal of Computational Physics},
  volume  = {231},
  number  = {14},
  pages   = {4578--4596},
  year    = {2012},
  doi     = {10.1016/j.jcp.2012.02.029}
}

@article{javani2024,
  author  = {Javani, Maryam and Roohi, Ehsan and Stefanov, Stefan},
  title   = {Symmetrized generalized and simplified {Bernoulli}-trials collision schemes in {DSMC}},
  journal = {Computers \& Fluids},
  volume  = {272},
  pages   = {106188},
  year    = {2024},
  doi     = {10.1016/j.compfluid.2024.106188}
}

@article{jin2020,
  author  = {Jin, Shi and Li, Lei and Liu, Jian-Guo},
  title   = {Random Batch Methods ({RBM}) for interacting particle systems},
  journal = {Journal of Computational Physics},
  volume  = {400},
  pages   = {108877},
  year    = {2020},
  doi     = {10.1016/j.jcp.2019.108877}
}

@misc{ju2026,
  author = {Ju, Zichang and Li, Lei and Yu, Yang},
  title  = {A particle method for the {Boltzmann} equation via amortized sampling from {Green's} function of the lifted linear operator},
  year   = {2026}, eprint = {2608.22880}, archivePrefix = {arXiv}
}

@article{karchani2015,
  author  = {Karchani, A. and Myong, R.S.},
  title   = {Convergence analysis of the direct simulation {Monte Carlo} based on the physical laws of conservation},
  journal = {Computers \& Fluids},
  volume  = {115},
  pages   = {98--114},
  year    = {2015},
  doi     = {10.1016/j.compfluid.2015.03.022}
}

@article{koura1986,
  author  = {Koura, Katsuhisa},
  title   = {Null-collision technique in the direct-simulation {Monte Carlo} method},
  journal = {The Physics of Fluids},
  volume  = {29},
  number  = {11},
  pages   = {3509--3511},
  year    = {1986},
  doi     = {10.1063/1.865826}
}

@inproceedings{lebeau2003,
  author    = {LeBeau, G. and Jacikas, K. and Lumpkin, F.},
  title     = {Virtual sub-cells for the direct simulation {Monte Carlo} method},
  booktitle = {41st Aerospace Sciences Meeting and Exhibit}, year = {2003},
  doi       = {10.2514/6.2003-1031}
}

@article{li2014,
  author  = {Li, Qin and Pareschi, Lorenzo},
  title   = {Exponential {Runge--Kutta} for the inhomogeneous {Boltzmann} equations with high order of accuracy},
  journal = {Journal of Computational Physics},
  volume  = {259},
  pages   = {402--420},
  year    = {2014},
  doi     = {10.1016/j.jcp.2013.11.020}
}

@article{li2020,
  author  = {Li, Junhong and Wu, Huibin and Cui, Ning},
  title   = {Bifurcation, chaos, and their control in a wheelset model},
  journal = {Mathematical Methods in the Applied Sciences},
  volume  = {43},
  number  = {12},
  pages   = {7152--7174},
  year    = {2020},
  doi     = {10.1002/mma.6454}
}

@article{lim2022,
  author  = {Lim, Gyuha and Zhu, Yajun and Xu, Kun},
  title   = {High-Order Unified Gas-Kinetic Scheme},
  journal = {Communications in Computational Physics},
  volume  = {32},
  number  = {4},
  pages   = {951--979},
  year    = {2022},
  doi     = {10.4208/cicp.oa-2022-0113},
  note    = {arXiv:2204.11784}
}

@inproceedings{mcdonald1988,
  author    = {McDonald, J. D. and Baganoff, D.},
  title     = {Vectorization of a particle simulation method for hypersonic rarefied flow},
  booktitle = {23rd Thermophysics, Plasmadynamics and Lasers Conference}, year = {1988},
  doi       = {10.2514/6.1988-2735}
}

@article{mckean1966,
  author  = {McKean, H. P.},
  title   = {Speed of approach to equilibrium for {Kac}'s caricature of a {Maxwellian} gas},
  journal = {Archive for Rational Mechanics and Analysis},
  volume  = {21},
  number  = {5},
  pages   = {343--367},
  year    = {1966},
  doi     = {10.1007/bf00264463}
}

@article{myong2019,
  author  = {Myong, R. S. and Karchani, A. and Ejtehadi, O.},
  title   = {A review and perspective on a convergence analysis of the direct simulation {Monte Carlo} and solution verification},
  journal = {Physics of Fluids},
  volume  = {31},
  number  = {6},
  pages   = {066101},
  year    = {2019},
  doi     = {10.1063/1.5093746}
}

@article{nanbu1980,
  author  = {Nanbu, Kenichi},
  title   = {Direct Simulation Scheme Derived from the {Boltzmann} Equation. I. Monocomponent Gases},
  journal = {Journal of the Physical Society of Japan},
  volume  = {49},
  number  = {5},
  pages   = {2042--2049},
  year    = {1980},
  doi     = {10.1143/jpsj.49.2042}
}

@article{nanbu1997,
  author  = {Nanbu, K.},
  title   = {Theory of cumulative small-angle collisions in plasmas},
  journal = {Physical Review E},
  volume  = {55},
  number  = {4},
  pages   = {4642--4652},
  year    = {1997},
  doi     = {10.1103/physreve.55.4642}
}

@misc{narayan2009,
  author = {Narayan, Akil and Kl{\"o}ckner, Andreas},
  title  = {Deterministic numerical schemes for the {Boltzmann} equation},
  year   = {2009}, eprint = {0911.3589}, archivePrefix = {arXiv}
}

@article{nourazar2010,
  author  = {Nourazar, S. S. and Ganjaei, A. A.},
  title   = {A new scheme developed for the numerical simulation of the {Boltzmann} equation using the direct simulation {Monte-Carlo} scheme for the flow about a sphere},
  journal = {Journal of Mechanical Science and Technology},
  volume  = {24},
  number  = {10},
  pages   = {1989--1996},
  year    = {2010},
  doi     = {10.1007/s12206-010-0715-7}
}

@article{nourazar2011,
  author  = {Nourazar, S.S. and Jahangiri, P. and Aboutalebi, A. and Ganjaei, A.A. and Nourazar, M. and Khadem, J.},
  title   = {On a modified Monte-Carlo method and variable soft sphere model for rarefied binary gas mixture flow simulation},
  journal = {International Journal of Computational Fluid Dynamics},
  volume  = {25},
  number  = {5},
  pages   = {271--285},
  year    = {2011},
  doi     = {10.1080/10618562.2011.583920}
}

@article{ohwada1998,
  author  = {Ohwada, Taku},
  title   = {Higher Order Approximation Methods for the {Boltzmann} Equation},
  journal = {Journal of Computational Physics},
  volume  = {139},
  number  = {1},
  pages   = {1--14},
  year    = {1998},
  doi     = {10.1006/jcph.1997.5869}
}

@article{ohwada2000,
  author  = {Ohwada, T.},
  title   = {Higher order time integration of spatially nonhomogeneous {Boltzmann} equation: Deterministic and stochastic computations},
  journal = {Transport Theory and Statistical Physics},
  volume  = {29},
  number  = {3--5},
  pages   = {495--508},
  year    = {2000},
  doi     = {10.1080/00411450008205887}
}

@article{pareschi1999,
  author  = {Pareschi, Lorenzo and Caflisch, Russel E.},
  title   = {An Implicit {Monte Carlo} Method for Rarefied Gas Dynamics},
  journal = {Journal of Computational Physics},
  volume  = {154},
  number  = {1},
  pages   = {90--116},
  year    = {1999},
  doi     = {10.1006/jcph.1999.6301}
}

@article{pareschi2000,
  author  = {Pareschi, L. and Russo, G.},
  title   = {Asymptotic preserving {Monte Carlo} methods for the {Boltzmann} equation},
  journal = {Transport Theory and Statistical Physics},
  volume  = {29},
  number  = {3--5},
  pages   = {415--430},
  year    = {2000},
  doi     = {10.1080/00411450008205882}
}

@article{pareschi2001,
  author  = {Pareschi, Lorenzo and Russo, Giovanni},
  title   = {Time Relaxed {Monte Carlo} Methods for the {Boltzmann} Equation},
  journal = {SIAM Journal on Scientific Computing},
  volume  = {23},
  number  = {4},
  pages   = {1253--1273},
  year    = {2001},
  doi     = {10.1137/s1064827500375916}
}

@article{pareschi2001lectures,
  author  = {Pareschi, Lorenzo and Russo, Giovanni},
  title   = {An introduction to {Monte Carlo} method for the {Boltzmann} equation},
  journal = {ESAIM: Proceedings},
  volume  = {10},
  pages   = {35--75},
  year    = {2001},
  doi     = {10.1051/proc:2001004}
}

@article{pareschi2005,
  author  = {Pareschi, Lorenzo and Trazzi, Stefano},
  title   = {Numerical solution of the {Boltzmann} equation by time relaxed {Monte Carlo} ({TRMC}) methods},
  journal = {International Journal for Numerical Methods in Fluids},
  volume  = {48},
  number  = {9},
  pages   = {947--983},
  year    = {2005},
  doi     = {10.1002/fld.969}
}

@article{pareschiwennberg2001,
  author  = {Pareschi, Lorenzo and Wennberg, Bernt},
  title   = {A recursive {Monte Carlo} method for the {Boltzmann} equation in the {Maxwellian} case},
  journal = {Monte Carlo Methods and Applications},
  volume  = {7},
  number  = {3--4},
  pages   = {349--357},
  year    = {2001},
  doi     = {10.1515/mcma.2001.7.3-4.349},
  note    = {Pages from OpenAlex; one other source gives 349--358}
}

@article{ploss1987,
  author  = {Ploss, H.},
  title   = {On simulation methods for solving the {Boltzmann} equation},
  journal = {Computing},
  volume  = {38},
  number  = {2},
  pages   = {101--115},
  year    = {1987},
  doi     = {10.1007/bf02240176}
}

@article{rader2006,
  author  = {Rader, D. J. and Gallis, M. A. and Torczynski, J. R. and Wagner, W.},
  title   = {Direct simulation {Monte Carlo} convergence behavior of the hard-sphere-gas thermal conductivity for {Fourier} heat flow},
  journal = {Physics of Fluids},
  volume  = {18},
  number  = {7},
  pages   = {077102},
  year    = {2006},
  doi     = {10.1063/1.2213640}
}

@article{ren2014,
  author  = {Ren, Wei and Liu, Hong and Jin, Shi},
  title   = {An asymptotic-preserving {Monte Carlo} method for the {Boltzmann} equation},
  journal = {Journal of Computational Physics},
  volume  = {276},
  pages   = {380--404},
  year    = {2014},
  doi     = {10.1016/j.jcp.2014.07.029}
}

@article{rjasanow1998,
  author  = {Rjasanow, Sergej and Wagner, Wolfgang},
  title   = {On time counting procedures in the {DSMC} method for rarefied gases},
  journal = {Mathematics and Computers in Simulation},
  volume  = {48},
  number  = {2},
  pages   = {151--176},
  year    = {1998},
  doi     = {10.1016/s0378-4754(98)00142-6}
}

@book{rjasanow2005,
  author    = {Rjasanow, Sergej and Wagner, Wolfgang},
  title     = {Stochastic Numerics for the {Boltzmann} Equation},
  series    = {Springer Series in Computational Mathematics},
  publisher = {Springer}, address = {Berlin, Heidelberg}, year = {2005},
  doi       = {10.1007/3-540-27689-0},
  note      = {Authors from the reference list of borghi2026; Crossref gives none}
}

@article{rjasanow2007,
  author  = {Rjasanow, Sergej and Wagner, Wolfgang},
  title   = {Time Splitting Error in {DSMC} Schemes for the Spatially Homogeneous Inelastic {Boltzmann} Equation},
  journal = {SIAM Journal on Numerical Analysis},
  volume  = {45},
  number  = {1},
  pages   = {54--67},
  year    = {2007},
  doi     = {10.1137/050643842}
}

@article{roohi2016,
  author  = {Roohi, Ehsan and Stefanov, Stefan},
  title   = {Collision partner selection schemes in {DSMC}: From micro/nano flows to hypersonic flows},
  journal = {Physics Reports},
  volume  = {656},
  pages   = {1--38},
  year    = {2016},
  doi     = {10.1016/j.physrep.2016.08.002}
}

@article{roohi2018,
  author  = {Roohi, Ehsan and Stefanov, Stefan and Shoja-Sani, Ahmad and Ejraei, Hossein},
  title   = {A generalized form of the {Bernoulli} Trial collision scheme in {DSMC}: Derivation and evaluation},
  journal = {Journal of Computational Physics},
  volume  = {354},
  pages   = {476--492},
  year    = {2018},
  doi     = {10.1016/j.jcp.2017.10.033}
}

@misc{roohi2026,
  author = {Roohi, Ehsan and Stefanov, Stefan and Shoja-Sani, Ahmad},
  title  = {Collision survival probabilities and transport bias in low-occupancy direct simulation {Monte Carlo}},
  year   = {2026}, eprint = {2611.40138}, archivePrefix = {arXiv}
}

@article{rosin2014,
  author  = {Rosin, M.S. and Ricketson, L.F. and Dimits, A.M. and Caflisch, R.E. and Cohen, B.I.},
  title   = {Multilevel {Monte Carlo} simulation of {Coulomb} collisions},
  journal = {Journal of Computational Physics},
  volume  = {274},
  pages   = {140--157},
  year    = {2014},
  doi     = {10.1016/j.jcp.2014.05.030},
  note    = {arXiv:1310.3591}
}

@article{russo2005a,
  author  = {Russo, G.},
  title   = {Comparison between time relaxed {Monte Carlo} method and majorant frequency scheme methods for the space homogeneous {Boltzmann} equation},
  journal = {AIP Conference Proceedings},
  volume  = {762},
  pages   = {571--576},
  year    = {2005},
  doi     = {10.1063/1.1941597},
  note    = {Crossref lists only one author; co-authors not checked}
}

@article{russo2005b,
  author  = {Russo, G.},
  title   = {Plane {Couette} Flow Computations by {TRMC} and {MFS} Methods},
  journal = {AIP Conference Proceedings},
  volume  = {762},
  pages   = {577--582},
  year    = {2005},
  doi     = {10.1063/1.1941598},
  note    = {Crossref lists only one author; co-authors not checked}
}

@article{shojasani2026,
  author  = {Shoja-sani, Ahmad and Roohi, Ehsan and Javani, Maryam and Akhlaghi, Hassan and Stefanov, Stefan},
  title   = {Efficient collision algorithms in {DSMC} for rarefied gas dynamics: Markovian {NTC}-pre-scan and {Bernoulli}-trial schemes},
  journal = {Vacuum},
  volume  = {247},
  pages   = {115138},
  year    = {2026},
  doi     = {10.1016/j.vacuum.2026.115138},
  note    = {arXiv:2506.17256}
}

@article{stefanov2011,
  author  = {Stefanov, Stefan K.},
  title   = {On {DSMC} Calculations of Rarefied Gas Flows with Small Number of Particles in Cells},
  journal = {SIAM Journal on Scientific Computing},
  volume  = {33},
  number  = {2},
  pages   = {677--702},
  year    = {2011},
  doi     = {10.1137/090751864}
}

@article{strang1968,
  author  = {Strang, Gilbert},
  title   = {On the Construction and Comparison of Difference Schemes},
  journal = {SIAM Journal on Numerical Analysis},
  volume  = {5},
  number  = {3},
  pages   = {506--517},
  year    = {1968},
  doi     = {10.1137/0705041}
}

@article{taheri2022,
  author  = {Taheri, Elmira and Roohi, Ehsan and Stefanov, Stefan},
  title   = {A symmetrized and simplified {Bernoulli} trial collision scheme in direct simulation {Monte Carlo}},
  journal = {Physics of Fluids},
  volume  = {34},
  number  = {1},
  pages   = {012010},
  year    = {2022},
  doi     = {10.1063/5.0076025}
}

@article{takizuka1977,
  author  = {Takizuka, Tomonor and Abe, Hirotada},
  title   = {A binary collision model for plasma simulation with a particle code},
  journal = {Journal of Computational Physics},
  volume  = {25},
  number  = {3},
  pages   = {205--219},
  year    = {1977},
  doi     = {10.1016/0021-9991(77)90099-7}
}

@article{trazzi2009,
  author  = {Trazzi, Stefano and Pareschi, Lorenzo and Wennberg, Bernt},
  title   = {Adaptive and Recursive Time Relaxed {Monte Carlo} Methods for Rarefied Gas Dynamics},
  journal = {SIAM Journal on Scientific Computing},
  volume  = {31},
  number  = {2},
  pages   = {1379--1398},
  year    = {2009},
  doi     = {10.1137/07069119x},
  note    = {arXiv:1009.2768}
}

@article{wagner1992,
  author  = {Wagner, Wolfgang},
  title   = {A convergence proof for {Bird}'s direct simulation {Monte Carlo} method for the {Boltzmann} equation},
  journal = {Journal of Statistical Physics},
  volume  = {66},
  number  = {3--4},
  pages   = {1011--1044},
  year    = {1992},
  doi     = {10.1007/bf01055714}
}

@article{wild1951,
  author  = {Wild, E.},
  title   = {On {Boltzmann}'s equation in the kinetic theory of gases},
  journal = {Mathematical Proceedings of the Cambridge Philosophical Society},
  volume  = {47},
  number  = {3},
  pages   = {602--609},
  year    = {1951},
  doi     = {10.1017/s0305004100026992}
}

@article{yang2026,
  author  = {Yang, Hao and Zhang, Jun},
  title   = {Multiscale simulation {Monte Carlo} method: Linking spatiotemporal discretization error analysis to algorithmic development},
  journal = {Journal of Computational Physics},
  volume  = {556},
  pages   = {114799},
  year    = {2026},
  doi     = {10.1016/j.jcp.2026.114799},
  note    = {One index gives the first author as Hao-Kun Yang}
}

@article{zhang2016,
  author  = {Zhang, Bin and Liu, Hong and Jin, Shi},
  title   = {An asymptotic preserving {Monte Carlo} method for the multispecies {Boltzmann} equation},
  journal = {Journal of Computational Physics},
  volume  = {305},
  pages   = {575--588},
  year    = {2016},
  doi     = {10.1016/j.jcp.2015.11.006}
}
```
