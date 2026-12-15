# Build plan

This file says what this repository is to hold, in enough detail to build it without any other context. Section 10 marks what is built so far, and has the steps that come after the article's fifteen tests.

## 1. Purpose

Build a particle solver for rarefied gas flows that runs the high-order direct simulation Monte Carlo method (H-DSMC) of any order beside the standard collision schemes, and use it to run a fixed set of fifteen tests. The tests answer one question: in which problems does the order of the collision step change the answer, by how much, and at what cost?

This repository is the home of H-DSMC. The solver is built around that method, and the fifteen tests are its first use and not its last: later ideas for the method are to be added to the same core. The standard schemes are here as baselines for the comparisons and nothing more.

The results feed Section 3, "Results and discussion", of this article, which shows them as figures:

**https://pouyan.ai/publications/high-order-dsmc**

## 2. The specification is the article

Read the article before writing code. What matters most:

| In the article | What it gives |
|---|---|
| Section 2.2 | The collision equation, the collision fraction $\zeta$, and the first order scheme, Eq. (7) |
| Sections 2.4 to 2.6 | The derivation of H-DSMC: the groups of collided particles, Eq. (15), and the sampling probabilities of any order, Eqs. (21) and (22) |
| Section 2.8 | The algorithm: collision counts, Eq. (29), rounds, and the rule for dummy collisions |
| Sections 2.9 and 2.10 | The check on Maxwell molecules, Eq. (32), and what an order costs, Eq. (33) |
| Section 3 | The fifteen tests: the map (Fig. 10), the matrix (Table 2), and a card for each test |

Equation, figure, table and test numbers in this plan are the article's. The article is adapted from the paper of 2012 (J. Comput. Phys. 231, 4578-4596). From Eq. (13) on, its derivation and its numbering are its own, so **build from the article and not from the printed paper**.

## 3. The method in one page

Convection and collisions are split. The collision step solves, in each cell,

$$\frac{\partial f}{\partial t} = \frac{1}{\mathrm{Kn}}\left[P(f,f)-\mu f\right]$$

where $\mu$ is an upper bound of the collision frequency, held constant over the step, and $P$ counts the dummy collisions that the bound brings with it. One number sets everything, the **collision fraction**

$$\zeta = \frac{\mu\,\Delta t}{\mathrm{Kn}}$$

the time step in mean collision times, or the mean number of collisions a particle has in one step. In dimensional terms, in a cell of number density $n$, $\zeta = n\,(\sigma_T c_r)_{max}\,\Delta t$.

**Groups.** Within one step the particles fall into groups by the collisions they carry. $f_0$ is the cell as the step found it, and

$$f_{j+1} = \frac{1}{(j+1)\,\mu}\sum_{l=0}^{j}P(f_l,f_{j-l})$$

so a particle of $f_j$ is made by drawing $l$ uniformly from $0,\ldots,j-1$ and letting a particle of $f_l$ collide with one of $f_{j-1-l}$.

**Probabilities.** A method of order $m$ samples the next step from the groups $f_0,\ldots,f_m$ with the probabilities

$$a^{(m)}_j(\zeta)=\sum_{k=j}^{m}c_{kj}\,\frac{\zeta^k}{k!},\qquad c_{kj}=(-1)^k\sum_{i=0}^{j}(-1)^i\binom{j}{i}(i+1)^k$$

They add up to one for every $m$ and $\zeta$, and are all nonnegative only for $\zeta\le 2/(m+1)$. Order 1 is Eq. (7): $1-\zeta$ and $\zeta$.

**Counts.** In a cell of $N$ particles the collisions are made in rounds $k=1,\ldots,m$, and round $k$ makes the group $f_k$. Working down from the last round,

$$N_{c_m}=\frac{N}{2}\,a^{(m)}_m,\qquad N_{c_k}=\frac{1}{2}\left(N a^{(m)}_k+\sum_{l=k+1}^{m}\frac{2}{l}\,N_{c_l}\right)$$

Counts that are not whole are rounded at random so that they are right on average. Each collision of round $k$ draws $l$ as above, takes one particle out of group $l$ and one out of group $k-1-l$, collides them, and puts both in group $k$. **A pair that the acceptance test turns down keeps its velocities but joins group $k$ all the same.** Groups last one step: at the start of the next, every particle is in group 0 again.

Every order makes the same number of collisions in a step, $\sum_k N_{c_k}=N\zeta/2$.

**What the solver does beyond this.** The counts above take every round to draw on the groups below it as it does on average, the $2/l$ of the formula. In one step of one cell the draws are not the average, and where a group holds few particles, or is to be left empty (as group $m-1$ is at the longest step), a round then asks for particles that are not there or leaves some that should be gone. The solver does four things about it. None is in the article, and with many particles in every group none changes the step:

1. *The draws are made before the collisions*, from the last round down. A round then makes what its group is to be left with and what the rounds above it will in fact take: $2N_{c_k}$ is the two together.
2. *What a group is owed is carried to the next step.* A group holds a whole number of particles and $N a_k$ is not whole. The difference is kept with the cell and made up at its next step, so that over the steps the group holds $N a_k$. A cell begins owed a random part of a collision, so that its first step is right on average too.
3. *An odd number is made even.* A collision puts two particles into its group, so a group that is asked for an odd number is left with one at the least. For a group whose share is less than a particle that is too many, and in the right part of the cases the round above makes one collision more, or one fewer, by turns, so that the group can be left empty. Where the round has no such collision to leave out, or the cell no room for one more, the number is left odd, and the step says so.
4. *Particles that have met are kept apart.* The two partners of $P(f_l,f_{k-1-l})$ are taken to be independent. Two particles that have met in this step are not, nor are two that have both met a third, and a partner is drawn among the particles of its group that have not.

The sum of the collisions is then $N\zeta/2$ on average and no longer the same whole number at every step.

### The method for a mixture

Section 2 of the article derives the method for one gas. This is the derivation for several, as built (`crates/hdsmc/src/mixture.rs`). It is also in the article, as part of its Section 3.3, Eqs. (35) to (39) (Section 11, item 2).

**The equation.** The gas $s$ has the distribution $f_s$ and the number density $n_s$, and each pair of gases $s$, $t$ a bound of its collision rate, $K_{st}=K_{ts}\ge(\sigma_T c_r)_{max}$ of that pair. With the dummy collisions that the bounds bring, the collision step of the gas $s$ solves

$$\frac{\partial f_s}{\partial t}=\sum_t P_{st}(f_s,f_t)-\mu_s f_s,\qquad \mu_s=\sum_t n_t K_{st},$$

where $P_{st}$ selects a pair of the gases $s$ and $t$ at the rate $K_{st}$ and lets it collide if $\alpha<\sigma_T c_r/K_{st}$. A particle of the gas $s$ meets another, in a collision or a dummy one, at the rate $\mu_s$.

**One rate for every gas.** The groups of Section 3 rest on one rate $\mu$ for all the particles: it is what makes the group of a particle depend on the number of its collisions alone. With a rate for each gas the weight of a particle would depend on the gases of all that it has met, and there would be no groups. So the bounds are **levelled**, $\mu_s=\mu$ for every gas. The gas that meets others most often sets $\mu$, and each other gas is given dummy collisions among its own particles to make up the difference:

$$\mu=\max_s\sum_t n_t(\sigma_T c_r)_{max,st},\qquad K_{ss}=(\sigma_T c_r)_{max,ss}+\frac{\mu-\mu_s}{n_s},\qquad K_{st}=(\sigma_T c_r)_{max,st}\ (s\ne t).$$

No smaller $\mu$ is to be had with a bound for each pair. Taking the largest bound for every pair, $K_{st}=K_{max}$, is levelled as it stands, with $\mu=nK_{max}$: more dummy collisions and a longer $\zeta$ for the same time step.

**Then the mixture is one gas.** Write $F$ for the distribution over the velocity and the name of the gas together. With levelled bounds $\partial F/\partial t=P(F,F)-\mu F$, and $P$ is bilinear as that of one gas is. Sections 2.4 to 2.8 of the article hold word for word: the groups $F_j$, the probabilities of Eqs. (21) and (22), the counts of Eq. (29), the longest step $2/(m+1)$, all with

$$\zeta=\mu\,\Delta t.$$

One thing has to be shown, for the recursion of the groups divides by $\mu$: that $P(F_l,F_{j-l})$ has $\mu n_s$ particles of the gas $s$. It has $\frac12\sum_t K_{st}\,(n^{(l)}_s n^{(j-l)}_t+n^{(j-l)}_s n^{(l)}_t)$, which is $\mu n_s$ if both groups have the gases in the shares of the cell, by the levelling. Group 0 is the cell, and so every group has the gases in the shares of the cell. Without the levelling the gas that meets others more often would crowd the higher groups.

**The algorithm** is that of one gas, with two changes to a collision of a round. The pair is drawn as before, one particle out of each of its two groups, and is kept with the probability $K_{st}/K_{max}$ of its two gases, and drawn again otherwise: pairs are then selected in proportion to their bounds. And the pair that is kept is put to the test $\alpha<\sigma_T c_r/K_{st}$, and collides with the velocity of its centre of mass kept, each of the two with the share of the relative velocity that the mass of the other gives it. If levelling leaves one bound more than twice the mean one (a gas of few particles that meets others seldom), the largest bound is taken for every pair instead, so that half of the pairs or more are kept at each draw.

**The baselines** have no groups and need no common rate. Bird's scheme and Nanbu's draw the pairs of a step with the largest bound of the cell, $N\,nK_{max}\Delta t/2$ of them, and select each with the probability $K_{st}/K_{max}$ of its two gases. The pairs selected are then those of a bound for each pair of gases, as many and of the same gases as in Bird's programs with each gas a group of its own: $N\,n\bar K\Delta t/2$ on average, with $\bar K=\sum_{s,t}x_sx_tK_{st}$ the mean bound of a pair. A pair that is not selected is not counted and is no dummy collision. In Nanbu's scheme its two particles are not drawn again in the step, so that every gas keeps its share among the particles not yet drawn.

**What a mixture costs H-DSMC** is then plain to see in the counts. Every method selects a pair in proportion to the bound of its two gases and counts it alike; the baselines select with the mean of the rates of the gases, $\sum_sx_s\mu_s$, and H-DSMC with the largest of them. The ratio of the two is what the levelling adds.

**What it gives.** For Maxwell molecules of two gases the drift between the gases decays at the rate $\nu_D=\kappa_{12}\,(n_1m_1+n_2m_2)/(m_1+m_2)$ and the difference of their temperatures at $\nu_E=2\kappa_{12}\,n\,m_1m_2/(m_1+m_2)^2$, with $\kappa_{12}$ the collision rate of two unlike molecules. Both are single lines of a set of linear equations for the mean velocities and the temperatures, so one step of the order $m$ leaves of each the first $m+1$ terms of the series of $e^{-x}$, with $x$ the rate times the step: $1-x$ for Nanbu's scheme, $1-x+x^2/2$ for the second order, and $e^{-x}$ itself for Bird's scheme.

## 4. The method and what it is compared with

Every test compares the same five lines: a reference, Bird's DSMC, Nanbu's scheme, and H-DSMC of the second and third order. They are not equals in the code. H-DSMC is the solver's own collision step, and the others are there to be compared with it. Section 9 says how the code keeps them apart.

**The solver's own method**

1. **H-DSMC of order $m$**, as in Section 3 above. The tests use $m=2$ and $m=3$; the code must take any order, and the article's figures go to $m=5$.
2. **The exact weights**, for Tests 14, 16 and 17: the same groups sampled with $e^{-\zeta}(1-e^{-\zeta})^j$, Eq. (24), cut off at a high group. These are the weights of the time relaxed methods and take any $\zeta$. This is the H-DSMC step with another table of probabilities, and not another scheme. The cut has to be set from the longest step to be taken, for what is above it is lumped into the last group: to lose no more than a millionth of the particles takes 20 groups at $\zeta=0.73$ and 270 at $\zeta=3$. In a flow the cut is set for the densest cell that a flow is left room for, 1.2 times the mean (Section 11, item 3): 18 groups at $\zeta=0.5$, 39 at 1 and 146 at 2.

**The baselines**

3. **Nanbu's scheme**, Eq. (7), in Babovsky's form: $N\zeta/2$ pairs chosen without replacement, so a particle collides at most once in a step. It is H-DSMC of order 1 and needs $\zeta\le1$. It is written a second time, on its own, so that it checks the H-DSMC step at order 1 and does not lean on it.
4. **Bird's DSMC**, the no time counter scheme: $N\zeta/2$ pairs picked one after another from all the particles of the cell, with replacement, so a particle may collide again within the step. It takes any $\zeta$.

   **On several processors** it is made another way, for Test 15 alone: the pairs of a step are drawn first and sorted into batches, each pair into the batch after the last that holds one of its two particles, and the pairs of a batch are made at once. Two pairs that hold the same particle are made in the order they were drawn in, and two that do not can be made in either order, so this is Bird's scheme and no other.

5. **The time relaxed Monte Carlo method** of Pareschi and Russo, of any order, for Test 17 (step 9; it is not in the article). With $\tau=1-e^{-\zeta}$, the share $(1-\tau)\tau^k$ of the particles of a cell is given the velocities of the term $k$ of the Wild sum, for $k$ up to the order $m$, and the share $\tau^{m+1}$ that is left is given velocities drawn from a gas in equilibrium. The first shares are the exact weights of item 2: what differs from H-DSMC is that the terms above the order are not made by collisions but replaced. It takes a step of any length, and it does not make $N\zeta/2$ collisions: it makes fewer, and at a long step next to none. How it is built, and from which texts, is in Section 7 (Tests 16 and 17, as built).

**The yardstick**

6. **The reference**: the exact answer where a test has one, and otherwise a run at a step so short that the method no longer matters.

All of them use the same acceptance test, $\alpha<\sigma_T c_r/(\sigma_T c_r)_{max}$ with $\alpha$ uniform in $[0,1)$, the same collision models and the same bound. $N\zeta/2$ is seldom a whole number: in Bird's scheme and in Nanbu's the part of a pair that is left over is carried to the next step of the cell, as Bird's programs do, and a cell begins with a random part of a pair, so that its first step is right on average too.

## 5. Gas models

| Model | Used by | Notes |
|---|---|---|
| Maxwell molecules, isotropic scattering | Tests 1, 3 to 6, 8, 10, 14, 15 | The collision rate does not depend on the relative speed: $\mu$ is exact and no pair is turned down. A collision keeps the velocity of the centre of mass and turns the relative velocity to a direction uniform on the sphere. |
| Hard spheres | Tests 2, 5, 6 | Rate proportional to the relative speed: needs the bound and dummy collisions. |
| Variable hard spheres | Tests 9, 11 | The model of the paper: $\sigma_T=\sigma_{ref}\,(c_{ref}/c_r)^{2\omega-1}$, with $\omega$ the exponent of the temperature in the viscosity, between 1/2 (hard spheres) and 1 (Maxwell molecules). In the tests $\omega=0.77$, that of air, and $\sigma_{ref}c_{ref}^{2\omega-1}$ is set so that a molecule has one collision in a unit of time, as with the other two gases (Section 7, Tests 9 and 11 as built). |
| Argon and helium, a mixture | Tests 7, 12, 13 | Needs H-DSMC for more than one gas, each pair of gases with its own bound of the collision rate. Derived and built: Section 3, the method for a mixture. |

## 6. Domains, boundaries and splitting

| Domain | Used by |
|---|---|
| One cell, no space (0D) | Tests 1 to 4, 7, 14, 15 |
| One dimension between two planes | Tests 5, 6, 8, 10, 13 |
| Between two cylinders, radial | Tests 9, 12 |
| Between two cylinders, radial and axial (axisymmetric) | Test 11 |

Boundaries needed: diffuse walls at a temperature, at rest or moving along themselves or spinning; specular walls; periodic ends; an inflow that feeds a steady beam.

Convection and collision are taken in turn (first order in $\Delta t$), and with Strang's splitting, half a convection step on either side of the collision step (second order). Test 10 runs both.

Sampling: time averages for steady flows, averages over runs for unsteady ones. The moments needed are density, velocity, temperature along each axis, shear stress, heat flux, the fourth moment of the speed, the share of particles above a speed, and for a mixture the same for each gas.

### The gas between two planes, as built

In the solver, `crates/hdsmc/src/planes.rs`. A particle has a place along $x$ and the three components of its velocity, and the gap is cut into cells of one width.

- **The ends** are two walls or periodic. A wall is a mirror, or it sends every molecule back with its own temperature and its own velocity along itself (a diffuse wall, at rest or sliding). A diffuse wall can send out a share of its molecules as a beam, all at one velocity straight into the gas: the inflow of Test 8.
- **A time step** is the flight of the whole step and then the collisions, or Strang's splitting. Over many steps the two differ only in where a step begins: Strang's is the other shifted by half a flight. The collision step is any that fills the slot of Section 9, so H-DSMC and both baselines run in it unchanged. Each cell hands the step its own particles and its own memory.
- **What a wall was given** (the molecules that hit it, and the momentum and the energy that came less what left) is counted at the wall, and **what crossed each face** between two cells (molecules, momentum and energy, towards larger $x$) is counted during the flight. In a steady flow the stress and the heat flux are read from the faces. That count has no error of sampling: it does not matter when in a step the gas is looked at, which the moments of the cells do depend on.
- **The moments of the cells** (number density, velocity, the three temperatures, shear stress and heat flux) are added up over as many looks at the gas as a run takes.
- **The number density of a cell** is set by one of three rules, of which the tests use the second (Section 11, item 3).
- **A cell whose collision fraction is above the longest step of its method stops the run**, and is named: the cell, its particles and its collision fraction. Empty cells and cells of one particle are stepped over.

### The gas between two cylinders, as built

In the solver, `crates/hdsmc/src/cylinders.rs`. One domain serves both rows of the table: the gap is cut into shells along the radius and into layers along the axis, and a cell is a ring. With one layer and periodic ends it is the radial domain. A particle has a radius, a height and the three components of its velocity, along the radius, around the axis and along the axis. An inner radius of zero is a cylinder filled to its axis, for Test 12.

- **Free flight is exact.** A particle flies in a straight line, which in these coordinates is a curve: its new radius and its new velocity along the radius and around the axis follow from the old ones in closed form, and its angular momentum about the axis is kept. The time at which it meets a cylinder is the root of a quadratic.
- **A cylinder** is a mirror, or it sends every molecule back with its own temperature and the speed of its surface (a diffuse wall, at rest or turning). **The ends** are periodic or two mirrors.
- **The shells** are of equal width or of equal volume.
- **What a cylinder was given** (molecules, and the angular momentum, the momentum along the axis and the energy that came less what left) is counted at the wall, layer by layer, and **what crossed each surface between two shells** during the flight. In a steady flow the torque is read from the surfaces, as the stress of the gas between two planes is read from its faces.
- **What the two domains share** is in `crates/hdsmc/src/domain.rs`: the collisions of the cells with the memory of each, the three rules for the number density of a cell, the cell that is refused, and the moments of the cells. The gas between two planes was moved onto it and behaves as before.
- **A shell that is thick takes angular momentum from the gas.** Two particles of one cell collide as if they were at one place. If they are at different radii, the collision keeps their momentum and not their angular momentum. Measured in a gas that turns with both cylinders as one body, in 6 shells 0.9 mean free paths thick: the outer cylinder is given $-0.0012\pm0.0001$ of its radius in angular momentum for each molecule that hits it, where 30 thin shells give none. It goes as the square of the thickness, and is the same for every method.

## 7. The tests

The tests form a chain: measure, predict, confirm. Parts 3.1 to 3.3 measure the error of a step and the coefficients it gives the gas; parts 3.4 and 3.5 predict flows from those coefficients and check the predictions; part 3.6 sets the bounds.

| # | Part | Test | Gas | Domain | Measured | Against |
|---|---|---|---|---|---|---|
| 1 | 3.1 | A beam into a gas at rest | Maxwell | 0D | Share of the beam not yet collided | $e^{-t}$, exact |
| 2 | 3.1 | The same beam among hard spheres | Hard spheres | 0D | Share of the beam not yet collided | $e^{-t/\tau_b}$, exact |
| 3 | 3.1 | A relaxation known for all time | Maxwell | 0D | Fourth moment of the speed; share of particles beyond 3.5 thermal speeds | The BKW solution, exact |
| 4 | 3.2 | One map of the error | Maxwell | 0D | Error of one step in four quantities, against their rates of relaxation; beside it, in the tail | Eq. (34); the series of the BKW solution |
| 5 | 3.3 | Viscosity: a gas sheared between two walls | Maxwell, hard spheres | Planes | Shear stress over rate of shear; decay of a shear wave | Chapman-Enskog; a very short step |
| 6 | 3.3 | Heat conduction between a hot and a cold wall | Maxwell, hard spheres | Planes | Heat flux over temperature gradient; Prandtl number | Chapman-Enskog; Pr = 2/3 |
| 7 | 3.3 | Diffusion: argon drifting through helium | Ar and He | 0D | Decay of the drift between the two gases | Exponential decay at a known rate |
| 8 | 3.4 | A beam through a slab of gas | Maxwell | Planes | Unscattered share of the beam against depth, steady | $e^{-x/\lambda_b}$, exact |
| 9 | 3.4 | The torque between two cylinders | VHS | Radial | Torque on the outer cylinder, below the onset of vortices | Prediction from Test 5; Kuhlthau's measurements |
| 10 | 3.5 | A wall set suddenly in motion | Maxwell | Planes | Velocity profile in time | Diffusion of momentum with the viscosity of Test 5; a very short step |
| 11 | 3.5 | Vortices between two cylinders | VHS | Axisymmetric | Critical speed, growth and strength of the ring vortices | Prediction from Test 5; Riechelmann and Nanbu |
| 12 | 3.5 | A mixture spun up | Ar and He | Radial | Times of spin-up and of separation | Prediction from Tests 5 and 7; the exact final state |
| 13 | 3.5 | Two gases left to mix | Ar and He | Planes | Mixing front in time | Equation of diffusion with the coefficient of Test 7 |
| 14 | 3.6 | Longer and longer steps | Maxwell | 0D | Error and collisions made, against the step | The exact relaxation |
| 15 | 3.6 | The same collisions, side by side | Maxwell | 0D | Time of a step against the number of processors | Bird's method on the same machine |

**Beyond the article.** Four more tests come after the fifteen (Section 10, steps 9 to 11, which say why). They are not in the article and have no cards: each is written out in this plan before it is built. Tests 16 to 19 are built (below: Tests 16 and 17, as built; Test 18, as built; Test 19, as built).

| # | Step | Test | Gas | Domain | Measured | Against |
|---|---|---|---|---|---|---|
| 16 | 9 | The exact weights in a flow | Maxwell, VHS | Planes, radial, axisymmetric | What Tests 5, 9 and 11 measure, with the exact weights as a fifth line, at $\zeta$ = 0.1, 0.3 and 0.5, and in Tests 5 and 9 at $\zeta$ = 1 and 2 | Bird's scheme at the same step; the viscosity of the step |
| 17 | 9 | The time relaxed Monte Carlo method beside H-DSMC | Maxwell | 0D, planes | The error of the relaxation of Test 3 and of the viscosity of Test 5, and the collisions made and the particles replaced, against the step, from a tenth of a mean collision time to five | The BKW solution, exact; Chapman-Enskog |
| 18 | 10 | A bound on the error of the time step | Maxwell | 0D | The error of one step and the error at the time 2, against the step, for the orders 1 to 5: of the scheme without particles, and of the particles, in the stress and in the share that has not yet collided | The bounds that `error-bound.md` proves: slopes of $m+1$ and of $m$ |
| 19 | 11 | A plasma coming to rest | Charged particles of one kind | 0D | What is left of a difference between the temperatures along and across an axis at the time 1, against the time for which a pair is kept, for Nanbu's scheme with every particle in one pair, Bird's scheme and H-DSMC of the second and third orders, each with four ways of drawing the angle | The plasma, by runs made ahead of time; the formulas of `charged-particles.md` for the rate at the start and for one step |

The article's card for each test has its full description and a schematic. Numbers that the cards give and the code needs:

- **Test 9 and 11**: Kuhlthau's two geometries. Inner radius 5.08 or 5.73 cm, outer radius 6.35 cm, length 3.81 cm, gas at 13.3 Pa, inner cylinder at 400 to 1400 revolutions per second.
- **Test 12**: a cylinder of radius 1.0 m and height 0.1 m, filled at 200 K and 2.76 Pa with equal parts of argon and helium, spun at 1000 rad/s. The final state is each gas turning with the cylinder as one body, with $n_i(r)\propto\exp(m_i\omega^2r^2/2kT)$ and as many atoms of each gas as were filled.
- **Rates of relaxation for Test 4**, in units of the collision rate: the unscattered beam 1, the stress 1/2, the heat flux 1/3, the fourth moment 1/3. The parameter $K$ of the BKW solution goes to 1 at the rate 1/6, but $K$ is not a mean over the particles and no quantity of the map relaxes at 1/6: see Section 11, item 8.

### Tests 1 to 4 and 14, as built

These are the tests of one cell, in `crates/tests`. Number density and temperature are one, the thermal speed is $\sqrt{kT/m}$, and for Maxwell molecules the collision rate is one, so that time is in mean collision times and the collision fraction of a step is its length. Every number below can be set in the request of a test; these are what a test runs with when nothing is asked for, sized for a browser.

| Test | Cell | Runs | What is run |
|---|---|---|---|
| 1 | 50 000 particles, a tenth of them the beam, at 4 thermal speeds | 8 | Each method at each step, to $t=3$ |
| 2 | 20 000 particles, 2% of them the beam, at 4 thermal speeds | 8 | Each method at each step, to $2\tau_b$ |
| 3 | 40 000 particles, the BKW solution at $K=3/5$ | 4 | Each method at each step, to $t=9$ |
| 4 | 50 000 particles for each of four gases | 16 | One step of each method at each step |
| 14 | 50 000 particles, temperatures 2.2 and 0.4 along and across | 8 | One step, at $\zeta$ = 0.1 to 3, each method as far as it goes |

- **The methods** are Bird's scheme, Nanbu's, and H-DSMC of the second and third order, at $\zeta$ = 0.1, 0.3 and 0.5. Test 14 adds the exact weights, with their highest group set so that a millionth of the particles at the most is above it. A method is left out at a step that it cannot take.
- **Every method of a run starts from the same gas** and draws its collisions from a stream of random numbers of its own, so a method gives the same curve whatever is run beside it. A run is known by its seed alone: run $i$ of a request has the seed of the first run plus $i$.
- **A gas is brought to rest and to unit temperature exactly** before its first step, by taking off its mean velocity and scaling its velocities. A collision step keeps both, so the exact answers, which are for such a gas, are the answers for this one and not for one that is at rest only to within its scatter.
- **Test 1: the particles of the beam differ by a millionth of the thermal speed.** A particle has not yet collided as long as it has its first velocity. Two particles of exactly one velocity are left as they were by a collision with each other, and would be counted as not yet collided: with a tenth of the gas in the beam the measured share came out as $1/(0.9\,e^{t}+0.1)$ and not $e^{-t}$, 7% too high at $t=1$. With the spread every collision of a beam particle is seen.
- **Test 2: every step is taken at its collision fraction.** The bound of the collision rate is found from the particles before each step and the length of the step is $\zeta/n(\sigma_Tc_r)_{max}$, some 0.04 to 0.2 of $\tau_b$. The bound rises by a few percent as the beam is scattered, so the steps shorten, and they differ a little from run to run. The first run goes on until the time asked for and the others take as many steps; each run is set against the exact answer at its own time. Here the beam has one velocity exactly, since hard spheres at rest to each other do not collide, and $\tau_b$ is taken for the density of the rest of the cell.
- **Test 3** measures at every step. The fourth moment relaxes at one rate and has a prediction for every order; the share of fast particles has none after the first step, since the gas of a method is then no longer a BKW solution.
- **Test 4** has five quantities: the four of the rates above, which are the map, and the share of fast particles of the gas of Test 3, which is kept beside the map (Section 11, item 8). The stress, the heat flux and the fourth moment are measured as the share that a step leaves of what the gas started with, and the fast particles by how many the step adds, over the way from the start to equilibrium of the exact solution.
- **A result** carries, for each method and step, the points of its curve (the mean of the runs, their spread, the error of the mean, the exact answer, what the method is to give by its order, and the error of the method taken run by run), and what its collision steps counted. With it go the lines that are known, the seeds, every parameter, and the version of the code.

### Tests 5, 6, 8 and 10, as built

These are the tests of the gas between two planes, in `crates/tests`. The units are those of the tests of one cell, and the mean free path is $\sqrt{8/\pi}=1.596$. Hard spheres are given the cross-section $\sqrt\pi/4$, with which they too collide once in a unit of time and have the same mean free path. A request names its gas. This is what each test runs with when nothing is asked for. Test 8 is sized for a browser, and the others for the runs that the article shows, which take minutes.

| Test | The gas | Runs | What is run |
|---|---|---|---|
| 5 | 100 000 particles in 200 cells, between walls 40 apart (25 mean free paths) that slide at $\pm0.3$. For the wave, 250 000 particles between periodic ends 100 apart | 8, and 64 of the wave | Each method at each step, for 4000 mean collision times after 600 to settle; Bird's scheme at $\zeta=0.05$ as the very short step |
| 6 | 400 000 particles in 200 cells, between walls 40 apart at the temperatures 1.1 and 0.9 | 8 | The same, for 1300 after 600; and for the Prandtl number the same gas sheared between walls at 1.0 |
| 8 | 6000 particles in 8 cells, between walls 16 apart. A tenth of what the wall at $x=0$ sends out is a beam at 4 thermal speeds, whose mean free path is 4 | 4 | Each method at $\zeta$ = 0.3 and 0.5, for 60 after 30 to settle, with Strang's splitting |
| 10 | 175 000 particles in 350 cells over 70. The wall at $x=0$ slides at 0.5 from $t=0$; the other end is a mirror | 64 | Each method at each step with both splittings, to $t=100$; Bird's scheme at $\zeta=0.05$ |

- **The coefficients of the theory** are those of Chapman and Enskog. For Maxwell molecules they are exact: $\mu=2T$ and $\kappa=\tfrac{15}{2}T$, a Prandtl number of 2/3, a stress that relaxes in 2 mean collision times and a heat flux in 3. For hard spheres they are the first approximation times 1.016034 and 1.025218: $\mu=1.2700\sqrt T$ and $\kappa=4.8057\sqrt T$, a Prandtl number of 0.6607.
- **What a time step does to a coefficient is known in closed form**, and is the prediction that every method is held to. A flux that relaxes in the time $\tau$ is built up by the gradient during each flight and cut down by each collision step to the share $r$ that the step leaves of a quantity relaxing at $1/\tau$: Eq. (34) for H-DSMC, $1-x$ for Nanbu's scheme and $e^{-x}$ for Bird's, with $x=\Delta t/\tau$. In the steady state the coefficient is

$$\frac{x}{2}\,\frac{1+r}{1-r}$$

  of that of the theory. For Bird's scheme this is $1+x^2/12$, which for hard spheres, with the viscosity to the first approximation, is the $16/(75\pi)\,(c_0\Delta t/\lambda)^2$ of Hadjiconstantinou (2000), $c_0=\sqrt{2kT/m}$, and for their heat conduction his $64/(675\pi)$. For Nanbu's it is $1-x/2$ exactly, and for the second order $1+x^2/(4-2x)$. For the viscosity of Maxwell molecules $x=\zeta/2$, and for their heat conduction $x=\zeta/3$:

  | Viscosity at $\zeta$ = | 0.1 | 0.3 | 0.5 |
  |---|---|---|---|
  | Bird's scheme | +0.02% | +0.19% | +0.52% |
  | Nanbu's scheme | −2.5% | −7.5% | −12.5% |
  | Second order | +0.06% | +0.61% | +1.79% |
  | Third order | +0.02% | +0.17% | not run |

  So in the viscosity the second order is not better than Bird's scheme: the collision step of Bird's scheme has no error of its own in a relaxation, and what is left to both is the splitting of flight and collisions, which the order of the collision step does not mend. Against Nanbu's scheme, the other scheme with a fixed number of collisions, the second order is 12 times nearer at $\zeta=0.3$ and 7 times at 0.5.
- **Test 5, the sheared gas.** The stress is the momentum counted at the faces between the cells over the whole run, the same at every face of a steady flow. The velocity is fitted over the middle half of the gap, away from the layers at the walls, against $\int dx/T^\omega$ with the measured temperature, since the gas is warmed by its own shear ($\omega$ = 1 for Maxwell molecules and 1/2 for hard spheres). The result also gives the slip of the gas at the walls, which Test 10 needs.
- **Test 5, the shear wave.** Between periodic ends, $u_y=U\sin kx$ dies as $e^{-\nu k^2t}$. The amplitude is fitted from 10 relaxation times of the stress on, over one time of decay, against $\int T^\omega dt$ with the temperature that the lost motion leaves. A wave of finite length dies a little slower than a long one, by $1-(\tfrac1{15}\tau_s^2+\tfrac25\tau_s\tau_q)k^2$ to the first order: for Maxwell molecules $1-\tfrac23\tau_s^2k^2$, the super-Burnett term, which is 1.05% for a wave 100 long. It is taken out, and what a method is to give has the same term with the relaxation times of its step. (The thirteen moment equations alone give the wrong sign here, $1+1.6k^2$: the first full run showed every method 1.7% low, and the term of the next moment, $\tfrac{16}{15}\tau_sk^2$ in the equation of the stress, put it right.)
- **Test 6.** The heat flux is the energy counted at the faces, and the conduction is $-(\omega+1)\,q$ over the slope of $T^{\omega+1}$ in the middle half. The Prandtl number is taken run by run from that and from the viscosity of the same method at the same step, measured as in Test 5 between walls at the mean temperature.
- **Test 8.** A molecule of the beam is unscattered as long as it has the velocity it was sent out with. The measured share in each cell is set against two things: the exact law for the number density that the run itself has, since the beam thins the gas near the wall by some 5%, and what the step of the method gives, a staircase: each collision step takes the same share off the beam wherever it is.
- **Test 10.** A gas over a wall that it slips past, $u=U+\ell\,\partial u/\partial x$ at the wall, has the closed form $u/U=\mathrm{erfc}\,\eta-e^{x/\ell+\nu t/\ell^2}\,\mathrm{erfc}(\eta+\sqrt{\nu t}/\ell)$ with $\eta=x/2\sqrt{\nu t}$, and the wall has given it the momentum $2\sqrt{\nu t/\pi}-\ell\,(1-e^{s^2}\mathrm{erfc}\,s)$ for each unit of $U$, with $s=\sqrt{\nu t}/\ell$. The momentum is counted at the wall, and the velocity is taken in layers 2 wide at a quarter, a half and the end of the run. What a method is to give is the run at a very short step, moved by as much as the closed form moves with the viscosity and the slip of its step: a gas of molecules is a little behind the closed form at the start, as the runs below show.
- **Three things of a few parts in a thousand are the same for every method, and are not taken out**: cells 0.125 mean free paths wide raise the viscosity by 0.18% (Alexander, Garcia and Alder 1998); a shear of 0.026 in a relaxation time of the stress lowers it by 0.21% for Maxwell molecules (Tij and Santos 1995); and the closed form of Test 10 is for a gas of one temperature. The run at a very short step has all of them, which is what it is for.

### What the runs of step 5 show

From the files of `results/`. Every number is the mean of its runs with the error of that mean, and "is to give" is the prediction of the closed form above for the step of the method.

**Test 5, the viscosity of Maxwell molecules**, over that of the theory (8 runs of the sheared gas, 64 of the wave):

| Method | $\zeta$ | Is to give | Sheared gas | Shear wave |
|---|---|---|---|---|
| Bird's scheme | 0.1 | 1.0002 | 0.9998 ± 0.0024 | 0.9986 ± 0.0019 |
| Bird's scheme | 0.3 | 1.0019 | 0.9993 ± 0.0024 | 1.0051 ± 0.0019 |
| Bird's scheme | 0.5 | 1.0052 | 1.0025 ± 0.0023 | 1.0049 ± 0.0016 |
| Nanbu's scheme | 0.1 | 0.9750 | 0.9702 ± 0.0016 | 0.9785 ± 0.0018 |
| Nanbu's scheme | 0.3 | 0.9250 | 0.9262 ± 0.0016 | 0.9284 ± 0.0017 |
| Nanbu's scheme | 0.5 | 0.8750 | 0.8722 ± 0.0021 | 0.8801 ± 0.0015 |
| Second order | 0.1 | 1.0006 | 0.9923 ± 0.0019 | 1.0021 ± 0.0018 |
| Second order | 0.3 | 1.0061 | 1.0057 ± 0.0030 | 1.0080 ± 0.0019 |
| Second order | 0.5 | 1.0179 | 1.0121 ± 0.0029 | 1.0179 ± 0.0020 |
| Third order | 0.1 | 1.0002 | 0.9956 ± 0.0022 | 1.0007 ± 0.0018 |
| Third order | 0.3 | 1.0017 | 1.0037 ± 0.0013 | 1.0033 ± 0.0020 |
| Bird's scheme, the very short step | 0.05 | 1.0001 | 0.9963 ± 0.0013 | 0.9975 ± 0.0019 |

**Test 5, hard spheres** (a step of $\zeta$ is 0.269 $\zeta$ mean collision times long):

| Method | $\zeta$ | Is to give | Sheared gas | Shear wave |
|---|---|---|---|---|
| Bird's scheme | 0.3 | 1.0003 | 0.9987 ± 0.0023 | 1.0053 ± 0.0020 |
| Bird's scheme | 0.5 | 1.0009 | 1.0031 ± 0.0025 | 1.0046 ± 0.0017 |
| Nanbu's scheme | 0.3 | 0.9682 | 0.9669 ± 0.0014 | 0.9726 ± 0.0017 |
| Nanbu's scheme | 0.5 | 0.9471 | 0.9504 ± 0.0032 | 0.9512 ± 0.0015 |
| Second order | 0.3 | 1.0010 | 1.0045 ± 0.0034 | 1.0058 ± 0.0017 |
| Second order | 0.5 | 1.0030 | 1.0066 ± 0.0023 | 1.0040 ± 0.0016 |
| Third order | 0.3 | 1.0003 | 1.0033 ± 0.0030 | 1.0041 ± 0.0016 |
| Bird's scheme, the very short step | 0.1 | 1.0000 | 0.9989 ± 0.0019 | 1.0030 ± 0.0018 |

- **Nanbu's scheme has a gas that is less viscous by a quarter of its step**: 3.0%, 7.4% and 12.8% at the three steps in the sheared gas of Maxwell molecules, where $1-\zeta/4$ says 2.5%, 7.5% and 12.5%. With hard spheres 3.3% and 5.0%, for 3.2% and 5.3%.
- **The second order is within 1.2% of the theory in the sheared gas and 1.8% by the wave**, at every step, and where it is off it is off as the closed form says: 1.79% at $\zeta=0.5$ by the wave, for 1.79%.
- **Bird's scheme and the third order cannot be told from the theory**, nor from each other, to the quarter of a percent of these runs.
- The two measurements agree, each within some two of its errors of what the method is to give. One number of the sheared gas is out by 4.4 of its errors (the second order at $\zeta=0.1$, where the wave is on its line). In 8 runs that comes up now and then among the 40 numbers of these tables.
- **A quarter of a percent is not accounted for.** The sheared gas of Maxwell molecules reads 0.3% below what the methods are to give on average, and 0.4% at the very short step, where the two known things of the last paragraph, the width of the cells and the shear, come to 0.03% together. It is the same for every method and was not chased further. For hard spheres the sheared gas at the very short step is $0.999\pm0.002$ of the theory, which bears out the 1.016 of the second approximation; their shear wave reads 0.4% high, the correction for its length being only a guide for them.
- **The slip of the gas at the walls**, which Test 10 needs, from the velocity of the sheared gas at the very short step in 32 runs: $2.81\pm0.02$ for Maxwell molecules (1.76 mean free paths) and $1.76\pm0.03$ for hard spheres (1.10 mean free paths, where the linearised Boltzmann equation has 1.11).

**Test 6, the heat conduction of Maxwell molecules**, over that of the theory, and the Prandtl number (8 runs):

| Method | $\zeta$ | Is to give | Heat conduction | Prandtl number |
|---|---|---|---|---|
| Bird's scheme | 0.1 | 1.0001 | 0.9975 ± 0.0031 | 0.6690 ± 0.0017 |
| Bird's scheme | 0.3 | 1.0008 | 0.9953 ± 0.0043 | 0.6695 ± 0.0028 |
| Bird's scheme | 0.5 | 1.0023 | 0.9844 ± 0.0034 | 0.6782 ± 0.0031 |
| Nanbu's scheme | 0.1 | 0.9833 | 0.9776 ± 0.0033 | 0.6646 ± 0.0020 |
| Nanbu's scheme | 0.3 | 0.9500 | 0.9423 ± 0.0047 | 0.6553 ± 0.0033 |
| Nanbu's scheme | 0.5 | 0.9167 | 0.9132 ± 0.0045 | 0.6382 ± 0.0037 |
| Second order | 0.1 | 1.0003 | 0.9870 ± 0.0042 | 0.6740 ± 0.0024 |
| Second order | 0.3 | 1.0026 | 0.9915 ± 0.0041 | 0.6728 ± 0.0034 |
| Second order | 0.5 | 1.0076 | 0.9971 ± 0.0050 | 0.6786 ± 0.0039 |
| Third order | 0.1 | 1.0001 | 0.9940 ± 0.0038 | 0.6712 ± 0.0033 |
| Third order | 0.3 | 1.0008 | 0.9863 ± 0.0033 | 0.6757 ± 0.0023 |
| Bird's scheme, the very short step | 0.05 | 1.0000 | 0.9949 ± 0.0022 | 0.6682 ± 0.0014 |

**Test 6, the heat conduction of hard spheres**, over that of the theory, and the Prandtl number (8 runs):

| Method | $\zeta$ | Is to give | Heat conduction | Prandtl number |
|---|---|---|---|---|
| Bird's scheme | 0.3 | 1.0001 | 0.9932 ± 0.0037 | 0.6657 ± 0.0024 |
| Bird's scheme | 0.5 | 1.0004 | 0.9974 ± 0.0048 | 0.6642 ± 0.0034 |
| Nanbu's scheme | 0.3 | 0.9800 | 0.9768 ± 0.0039 | 0.6620 ± 0.0021 |
| Nanbu's scheme | 0.5 | 0.9666 | 0.9600 ± 0.0050 | 0.6524 ± 0.0023 |
| Second order | 0.3 | 1.0004 | 1.0022 ± 0.0058 | 0.6572 ± 0.0057 |
| Second order | 0.5 | 1.0012 | 1.0049 ± 0.0075 | 0.6605 ± 0.0060 |
| Third order | 0.3 | 1.0001 | 0.9994 ± 0.0078 | 0.6615 ± 0.0056 |
| Bird's scheme, the very short step | 0.1 | 1.0000 | 0.9957 ± 0.0072 | 0.6652 ± 0.0036 |

- **Nanbu's scheme has a gas that conducts less by a sixth of its step**: 2.2%, 5.8% and 8.7% at the three steps for Maxwell molecules, where $1-\zeta/6$ says 1.7%, 5% and 8.3%. With hard spheres 2.3% and 4.0%, for 2.0% and 3.3%.
- **Its Prandtl number falls with the step**, since its viscosity loses a quarter of the step and its conduction a sixth: 0.665, 0.655 and 0.638 for Maxwell molecules, where the closed form says 0.661, 0.649 and 0.636. The other methods keep the 2/3 of the gas to within 2%.
- **Bird's scheme, the second and the third order cannot be told apart in the conduction**, to the 0.3 to 0.5% of these runs.
- **Every method reads about 0.9% low in the conduction of Maxwell molecules**, and the very short step 0.5%, where the width of the cells should put them 0.07% high. Of all that was looked at, only the width of the gap changes it: in a gap twice as wide Bird's scheme has $1.004\pm0.003$ of the theory, and in one half as wide 0.95. Within the gap of the runs it is the same: the slope of the middle two fifths gives 0.997 at the very short step, where that of the middle half gives 0.995. So it is taken to be the layers at the walls, reaching farther into the middle half of the gap than the few mean free paths they are known for. That is a reading of these numbers and was not proved, and the quarter of a percent of the viscosity may be the same thing. Between the layers nothing else is expected of Maxwell molecules, for which the law of Fourier holds exactly there (Asmolov, Makashev and Nosik 1979). It is the same for every method, and makes the Prandtl numbers read 0.7% high on average, 0.2% at the very short step.
- One number of the hard spheres is out by 3.9 of its errors: the viscosity of Nanbu's scheme at $\zeta=0.3$, measured again here for the Prandtl number, is 0.979 where it is to give 0.970, and Test 5 has 0.967 for it.

**Test 8, the beam through a slab** (64 runs of 20 000 particles), the share of the beam that is unscattered 2.25 of its mean free paths into the gas:

| Method | $\zeta$ | The law | The step is to give | Measured |
|---|---|---|---|---|
| Bird's scheme | 0.1 | 0.1147 | 0.1148 | 0.1146 ± 0.0007 |
| Bird's scheme | 0.3 | 0.1147 | 0.1149 | 0.1132 ± 0.0007 |
| Bird's scheme | 0.5 | 0.1145 | 0.1170 | 0.1162 ± 0.0007 |
| Nanbu's scheme | 0.1 | 0.1146 | 0.1027 | 0.1027 ± 0.0007 |
| Nanbu's scheme | 0.3 | 0.1148 | 0.0780 | 0.0778 ± 0.0005 |
| Nanbu's scheme | 0.5 | 0.1150 | 0.0546 | 0.0546 ± 0.0005 |
| Second order | 0.1 | 0.1145 | 0.1151 | 0.1154 ± 0.0006 |
| Second order | 0.3 | 0.1146 | 0.1192 | 0.1187 ± 0.0007 |
| Second order | 0.5 | 0.1146 | 0.1317 | 0.1315 ± 0.0007 |
| Third order | 0.1 | 0.1146 | 0.1147 | 0.1140 ± 0.0007 |
| Third order | 0.3 | 0.1146 | 0.1145 | 0.1154 ± 0.0007 |

All 88 points are on what the step of their method is to give: 0.95 of their errors on average and 2.4 at the worst. At $\zeta=0.5$ Nanbu's scheme lets less than half of the beam through that should arrive, and the second order 15% too much. Bird's scheme is 1.5% above the law there, as the staircase of its step says it should be (2.2%): a molecule of the beam flies a whole cell from one collision step to the next. The third order at $\zeta=0.3$ is within 1% of the law.

**Test 10, the wall set in motion over Maxwell molecules** (64 runs): the momentum that the wall has given the gas by the end of the run, over that of the closed form:

| Method | $\zeta$ | Is to give | Flight and collisions in turn | Strang's splitting |
|---|---|---|---|---|
| Bird's scheme | 0.1 | 0.9908 | 0.9902 ± 0.0019 | 0.9901 ± 0.0020 |
| Bird's scheme | 0.3 | 0.9915 | 0.9911 ± 0.0017 | 0.9877 ± 0.0018 |
| Bird's scheme | 0.5 | 0.9929 | 0.9945 ± 0.0021 | 0.9918 ± 0.0020 |
| Nanbu's scheme | 0.1 | 0.9801 | 0.9785 ± 0.0020 | 0.9816 ± 0.0021 |
| Nanbu's scheme | 0.3 | 0.9585 | 0.9591 ± 0.0020 | 0.9592 ± 0.0019 |
| Nanbu's scheme | 0.5 | 0.9361 | 0.9385 ± 0.0019 | 0.9411 ± 0.0019 |
| Second order | 0.1 | 0.9910 | 0.9900 ± 0.0024 | 0.9921 ± 0.0020 |
| Second order | 0.3 | 0.9932 | 0.9947 ± 0.0019 | 0.9938 ± 0.0017 |
| Second order | 0.5 | 0.9981 | 0.9996 ± 0.0015 | 0.9957 ± 0.0022 |
| Third order | 0.1 | 0.9908 | 0.9929 ± 0.0020 | 0.9884 ± 0.0018 |
| Third order | 0.3 | 0.9914 | 0.9915 ± 0.0021 | 0.9899 ± 0.0020 |
| Bird's scheme, the very short step | 0.05 | | | 0.9907 ± 0.0018 |

**Test 10, the wall set in motion over hard spheres** (64 runs): the momentum that the wall has given the gas by the end of the run, over that of the closed form:

| Method | $\zeta$ | Is to give | Flight and collisions in turn | Strang's splitting |
|---|---|---|---|---|
| Bird's scheme | 0.3 | 0.9925 | 0.9931 ± 0.0020 | 0.9967 ± 0.0019 |
| Bird's scheme | 0.5 | 0.9928 | 0.9924 ± 0.0021 | 0.9919 ± 0.0019 |
| Nanbu's scheme | 0.3 | 0.9785 | 0.9805 ± 0.0024 | 0.9780 ± 0.0025 |
| Nanbu's scheme | 0.5 | 0.9690 | 0.9682 ± 0.0020 | 0.9693 ± 0.0021 |
| Second order | 0.3 | 0.9929 | 0.9931 ± 0.0024 | 0.9900 ± 0.0020 |
| Second order | 0.5 | 0.9937 | 0.9966 ± 0.0023 | 0.9968 ± 0.0021 |
| Third order | 0.3 | 0.9925 | 0.9923 ± 0.0022 | 0.9951 ± 0.0020 |
| Bird's scheme, the very short step | 0.1 | | | 0.9924 ± 0.0022 |

- **Every method is below the closed form, the very short step too**: by 3.3% at a quarter of the run and 0.9% at its end for Maxwell molecules, and by 2.3% and 0.8% for hard spheres. It does not change with the speed of the wall (0.991, 0.990 and 0.995 at the end, for walls at 0.25, 0.5 and 1). The closed form has a gas that slips from the first moment as it does in a steady shear, and a gas of molecules takes a mean collision time or two to come to that: its momentum is that of the closed form between one and two mean collision times earlier. So a method is held to the run at the very short step, moved by as much as the closed form moves with the viscosity and the slip of its step: the column "is to give".
- **Against that run each method is where its viscosity puts it.** At $\zeta=0.5$ the gas of Nanbu's scheme has taken 5.1% less momentum from the wall than at the very short step, where its viscosity says 5.5%, and that of the second order 0.5 to 0.9% more, for 0.7%.
- **The two splittings cannot be told apart**, at any step: over the 18 pairs of the two tables they differ by 0.9 of the errors of their difference on average and 1.7 at the worst, with errors of 0.3%. In this flow Strang's splitting is the other shifted by half a flight, which at $\zeta=0.5$ is 0.15% of the momentum.
- The velocity at each height and at each of the three times is on what the method is to give: over the 3780 points of the two gases, 1.0 of the errors of the two runs on average, and 3.5 at the worst.

### Tests 9 and 11, as built

These are the tests of the gas between two cylinders, in `crates/tests`. They are run ahead of time: Test 9 takes an hour on a laptop of ten processors and Test 11 five.

**The gas** is variable hard spheres with $\omega=0.77$, that of air (Bird 1994), which was the gas of Kuhlthau's experiment. The units are those of the other tests: a molecule has one collision in a unit of time and the mean free path is 1.596. Its coefficients at unit temperature, by the theory of Chapman and Enskog:

$$\mu_1=\frac{15}{8}\sqrt\pi\;\frac{4^{\,\omega-1/2}}{\Gamma(9/2-\omega)}\Big/\sigma_{ref}c_{ref}^{2\omega-1}=1.5880,\qquad \kappa_1=\tfrac{15}{4}\mu_1$$

to the first approximation, which is that of hard spheres at $\omega=1/2$ and of Maxwell molecules at 1. The second approximation is known in closed form for such molecules (Chapman and Cowling, Section 10.31): with $s=2\omega-1$ it raises the viscosity by $3(1-s)^2/(202-6s)$ and the heat conduction by $(1-s)^2/(44-2s)$. For hard spheres the whole series gives a little more than its second term, and the same share more is taken here: factors of 1.0034 and 1.0055, so $\mu=1.5935\,T^{0.77}$, $\kappa=5.988\,T^{0.77}$ and a Prandtl number of 0.6653. Measured at a very short step as in Tests 5 and 6: the viscosity is $0.9987\pm0.0012$ of that and the heat conduction $1.001\pm0.004$. The bound of the collision rate is set at 8 thermal speeds of the hottest gas, as for hard spheres, and a step of the collision fraction $\zeta$ is $0.55\,\zeta$ mean collision times long in a gas at unit temperature.

**The cylinders** are Kuhlthau's, with the wider gap: radii of 5.08 and 6.35 cm, a radius ratio of 0.8. With air at 13.3 Pa, taken at 293 K (the temperature is not in the article), the mean free path is 0.40 mm, and in the units of the tests the radii are 204.0 and 255.0: the gap is 32 mean free paths. A thermal speed is 290 m/s, so 400 to 1400 turns a second are 0.44 to 1.54 thermal speeds at the surface of the inner cylinder. The narrower gap, 15.6 mean free paths, is asked for by its radii.

| Test | The gas | Runs | What is run |
|---|---|---|---|
| 9 | 100 000 particles in 200 shells (0.16 mean free paths wide), one layer, periodic ends. The inner cylinder at 0.4403, 0.8805, 1.2107 and 1.5409 thermal speeds (400, 800, 1100 and 1400 turns a second) | 8 | Each method at each step, for 1600 mean collision times after 400 to settle; Bird's scheme at $\zeta=0.05$ as the very short step |
| 11 | The same cylinders in a gas twice as dense: radii 407.9 and 509.9, a gap 64 mean free paths wide, between mirrors one gap apart. 600 000 particles in 120 shells and 120 layers. The inner cylinder at 1.5, 1.9, 2.1 and 2.3 thermal speeds | 2 | Each method at $\zeta=0.3$, for 20 000 mean collision times from the flow without vortices; Bird's scheme at $\zeta=0.1$ |

- **Two more things were measured for the walls**, as the slip was for Test 10. The slip length of the variable hard spheres, from Test 5 at a very short step: $2.22\pm0.02$ (1.39 mean free paths). And the jump of the temperature at a wall, which Test 6 now gives: carried on to a wall, the line of the temperature in the middle of the gap misses the temperature of the wall by its gradient times a jump length. For a gas of unit temperature and number density it is 5.41 for Maxwell molecules, 3.36 for hard spheres (2.11 mean free paths, where the linearised Boltzmann equation has 2.13) and $4.37\pm0.07$ for the variable hard spheres. Both lengths go as the mean free path of the gas at the wall, $T^{\omega+1/2}/p$.
- **Test 9, what the viscosity predicts.** A slow flow of a gas that slips by the length $\ell$ at both walls has the torque $G_0/(1+2\ell K)$ on a unit of height, with $G_0=4\pi\mu UR_1R_2^2/(R_2^2-R_1^2)$ that of a gas that sticks and $K=(R_1^3+R_2^3)/(R_1R_2(R_2^2-R_1^2))$: 0.916 of $G_0$ here. But the flow is not slow. At 1400 turns a second the shear heats the gas by 11%, which makes it 8% more viscous, and the gas is thrown outwards, 7% thinner at the inner cylinder and 9% denser at the outer one. So the prediction is the steady flow of a gas with the viscosity of Test 5 and the heat conduction of Test 6, both rising as $T^\omega$, that slips and whose temperature jumps at the walls. With $\omega_g=u/r$, $g$ the torque over $2\pi$ and $C$ the energy that crosses a surface over $2\pi$, both the same at every radius,

$$\frac{d\omega_g}{dr}=-\frac{g}{\mu(T)\,r^3},\qquad\frac{dT}{dr}=\frac{g\,\omega_g-C}{\kappa(T)\,r},\qquad\frac{dp}{dr}=n\,\omega_g^2\,r,$$

  integrated from one cylinder to the other, with $g$, $C$ and the pressure at the inner cylinder found by Newton's method from the slip, the jump and the amount of gas. Checked against the closed forms that there are: the torque and the temperature of a gas with even coefficients that sticks, and the slow flow with slip. It gives 0.9206, 0.9337, 0.9492 and 0.9695 of $G_0$ at the four speeds.
- **Test 9, what a method is to give.** The same flow with the viscosity and the heat conduction of the step of the method ($x/2\cdot(1+r)/(1-r)$, Tests 5 and 6 as built), and a slip and a jump longer or shorter by as much. As in Test 10 it is set from the run at a very short step at the same speed, times what the prediction changes by from the coefficients of that run to those of the method.
- **The torque is counted at the surfaces between the shells**, over the whole run: the angular momentum that crosses, the same at every surface of a steady flow. Every run starts from the gas that the equations give, as dense, as fast and as hot in each shell.
- **Shells must be thin.** Shells half a mean free path wide pass 2% more torque than the prediction, and shells a quarter wide agree with it to half a percent. The test has shells 0.16 mean free paths wide.
- **Test 11, the gas.** The article's card has the cylinders of Test 9 with the inner one turning faster. In the gas of the experiment that gives no vortices at any speed: turned faster the gas is heated and becomes more viscous, and its Reynolds number (below) does not get above 90 where vortices need 95. Run at 3, 4 and 5 thermal speeds, with 150 000 particles for 6000 mean collision times, it has none, and its torque is within 1% of that of the flow without vortices. So the test has the same cylinders in a gas twice as dense, 26.6 Pa. In the units of the tests that is cylinders twice as large. See Section 11, item 10.
- **Test 11, the ends** are mirrors, one gap apart: one vortex has room. In long cylinders the vortices that form first are 1.003 gaps high. Kuhlthau's cylinders are three gaps long.
- **Test 11, what is measured.** The velocity along the radius of a ring of $n$ vortices goes as $\cos(n\pi z/H)$ along the axis. The strength of the vortices is $a_n=(2/\text{cells})\sum v_r\sin(\pi x)\cos(n\pi z/H)$ over the cells, with $x$ from 0 to 1 across the gap, taken from the mean velocity of the cells in each of 80 stretches of the run. The scatter of $N$ particles gives it $2/\sqrt N$ at the most, and a run has vortices if it ends with five times that. The strength in the end and the torque are of the last quarter of the run. The growth rate is the slope of the logarithm of the strength from a tenth to a half of its value in the end. The critical speed is where the straight line through the squares of the strengths, of the speeds that have vortices, comes down to nothing. Vortices grow out of the scatter of the particles, and when they begin to is left to chance: a run whose vortices are more than 1.1 times as strong in the second half of its last quarter as in the first half was not long enough, the result says so, and its speed is left out of the critical speed.
- **Test 11, what the viscosity predicts.** In a liquid between cylinders of the radius ratio 0.8, vortices form when the Reynolds number $Ud/\nu$ is above 94.73 (the linear theory, computed again here by finite differences: 94.734, with vortices 1.003 gaps high; and 68.19 and 131.61 for the ratios 0.5 and 0.9, the values of the tables). For the gas the Reynolds number is taken with the speed of the gas at the inner cylinder, the mean number density and the viscosity at the mean temperature, all from the flow without vortices of Test 9. That is an estimate: the critical speed it gives, 1.628, is not exact as the predictions of the other tests are. What a method is to give is set from the run at a very short step: the speed at which the gas of the method has the Reynolds number that the gas of that run has at its own critical speed.
- **Test 11, the number density of a cell** is its mean over its last 200 steps, for every method, where the other tests have $N-1$ (Section 11, item 3). A cell has 42 particles on average, and with $N-1$ some cell at some step of a long run is above the longest step of the second and third order.

### What the runs of step 6 show

The files are in `results`, made by `results/make.sh`. Every number is a mean of the runs with the error of that mean.

**Test 9, the torque between two cylinders** (8 runs): the torque on the outer cylinder over $G_0$, that of a slow flow of a gas that sticks to the walls. Under each measured number, what the method is to give.

| Method | $\zeta$ | 400 turns a second | 800 turns a second | 1100 turns a second | 1400 turns a second |
|---|---|---|---|---|---|
| Bird's scheme | 0.1 | 0.9210 ± 0.0044<br>0.9199 | 0.9322 ± 0.0018<br>0.9349 | 0.9472 ± 0.0007<br>0.9475 | 0.9666 ± 0.0011<br>0.9669 |
| Bird's scheme | 0.3 | 0.9166 ± 0.0031<br>0.9205 | 0.9310 ± 0.0013<br>0.9356 | 0.9480 ± 0.0012<br>0.9481 | 0.9677 ± 0.0011<br>0.9675 |
| Bird's scheme | 0.5 | 0.9227 ± 0.0042<br>0.9218 | 0.9352 ± 0.0016<br>0.9368 | 0.9487 ± 0.0016<br>0.9493 | 0.9714 ± 0.0011<br>0.9688 |
| Nanbu's scheme | 0.1 | 0.9104 ± 0.0019<br>0.9057 | 0.9184 ± 0.0017<br>0.9206 | 0.9340 ± 0.0011<br>0.9330 | 0.9530 ± 0.0006<br>0.9522 |
| Nanbu's scheme | 0.3 | 0.8774 ± 0.0029<br>0.8774 | 0.8909 ± 0.0015<br>0.8919 | 0.9037 ± 0.0013<br>0.9041 | 0.9245 ± 0.0013<br>0.9230 |
| Nanbu's scheme | 0.5 | 0.8504 ± 0.0028<br>0.8489 | 0.8624 ± 0.0008<br>0.8631 | 0.8748 ± 0.0012<br>0.8751 | 0.8962 ± 0.0011<br>0.8935 |
| Second order | 0.1 | 0.9164 ± 0.0037<br>0.9201 | 0.9337 ± 0.0016<br>0.9351 | 0.9480 ± 0.0014<br>0.9476 | 0.9687 ± 0.0013<br>0.9671 |
| Second order | 0.3 | 0.9198 ± 0.0048<br>0.9220 | 0.9333 ± 0.0017<br>0.9371 | 0.9517 ± 0.0016<br>0.9496 | 0.9723 ± 0.0006<br>0.9691 |
| Second order | 0.5 | 0.9278 ± 0.0027<br>0.9262 | 0.9369 ± 0.0025<br>0.9413 | 0.9543 ± 0.0019<br>0.9538 | 0.9748 ± 0.0008<br>0.9733 |
| Third order | 0.1 | 0.9183 ± 0.0032<br>0.9199 | 0.9336 ± 0.0014<br>0.9349 | 0.9474 ± 0.0010<br>0.9475 | 0.9692 ± 0.0011<br>0.9669 |
| Third order | 0.3 | 0.9248 ± 0.0021<br>0.9205 | 0.9340 ± 0.0021<br>0.9355 | 0.9483 ± 0.0007<br>0.9480 | 0.9690 ± 0.0012<br>0.9675 |
| Bird's scheme, the very short step | 0.05 | 0.9198 ± 0.0030<br>0.9206 | 0.9349 ± 0.0022<br>0.9337 | 0.9474 ± 0.0016<br>0.9492 | 0.9669 ± 0.0012<br>0.9695 |
| What the viscosity predicts | | 0.9206 | 0.9337 | 0.9492 | 0.9695 |


- **The run at a very short step has the torque that the viscosity predicts**, at all four speeds: it is off by $-0.08$, $+0.13$, $-0.19$ and $-0.27\%$, and by 2.2 of its own errors at the worst. The prediction has nothing fitted to this flow: the viscosity and the heat conduction are those of the theory, which Tests 5 and 6 confirmed, and the slip and the jump were measured between two planes. The heating matters: at 1400 turns a second the torque is 5.5% above that of a slow flow that slips, 0.9162 of $G_0$. The gas is then heated to 1.114 of the temperature of its walls and is 1.098 of its mean number density at the outer cylinder.
- **Every method at every step gives what its viscosity says.** Of the 44 points of the methods, each set against the run at a very short step, the measured torque is off by 0.86 of its errors on average (the root of the mean square) and by 2.3 at the worst.
- **In the mean of the four speeds**, against the run at a very short step, each to about 0.1%:

  | Torque at $\zeta$ = | 0.1 | 0.3 | 0.5 |
  |---|---|---|---|
  | Bird's scheme | −0.05% (is to give +0.01%) | −0.15% (+0.07%) | +0.24% (+0.21%) |
  | Nanbu's scheme | −1.41% (−1.52%) | −4.58% (−4.58%) | −7.57% (−7.65%) |
  | Second order | −0.06% (+0.02%) | +0.21% (+0.24%) | +0.66% (+0.68%) |
  | Third order | −0.02% (+0.01%) | +0.19% (+0.07%) | not run |

  So what Test 5 measured between two planes predicts a flow between two cylinders, method by method. At $\zeta=0.5$ Nanbu's scheme passes 7.6% too little torque and the second order 0.7% too much, 11 times nearer. As in Test 5, the second order is not nearer than Bird's scheme.
- **No collision step of any run counted anything**: the cells, of 500 particles, are large enough for both orders.
- **Kuhlthau's measurements are not in the result** (Section 11, item 4).

**Test 6, made again** with the jump of the temperature at its walls: every number of step 5 is as it was, to the last digit, and the run at a very short step has a jump length of 5.42 ± 0.07 for Maxwell molecules and of 3.37 ± 0.11 for hard spheres (3.39 and 2.11 mean free paths). The same test with the variable hard spheres of Tests 9 and 11, in 20 runs, gives 4.37 ± 0.07, and Test 5 gives them a slip length of 2.22 ± 0.02 in 24 runs: the two lengths that the predictions of Tests 9 and 11 are made with.

**Test 11, vortices between two cylinders** (2 runs): at each speed of the inner cylinder, the strength of the vortices in the end over that speed, and under it the torque on the outer cylinder over that of the flow without vortices. A strength in brackets is no more than the scatter of the particles gives: no vortices.

| Method | $\zeta$ | 1.5 | 1.9 | 2.1 | 2.3 | Critical speed | Is to give |
|---|---|---|---|---|---|---|---|
| Bird's scheme | 0.3 | (0.0011 ± 0.0004)<br>1.012 ± 0.001 | 0.0270 ± 0.0002<br>1.272 ± 0.002 | 0.0314 ± 0.0001<br>1.378 ± 0.002 | 0.0342 ± 0.0001<br>1.463 ± 0.003 | 1.609 ± 0.003 | 1.621 |
| Nanbu's scheme | 0.3 | (0.0033 ± 0.0010)<br>0.977 ± 0.003 | 0.0299 ± 0.0001<br>1.286 ± 0.000 | 0.0336 ± 0.0001<br>1.380 ± 0.002 | 0.0363 ± 0.0001<br>1.466 ± 0.002 | 1.558 ± 0.002 | 1.527 |
| Second order | 0.3 | (0.0007 ± 0.0002)<br>1.021 ± 0.001 | 0.0264 ± 0.0001<br>1.271 ± 0.003 | 0.0306 ± 0.0000<br>1.371 ± 0.002 | 0.0337 ± 0.0000<br>1.460 ± 0.000 | 1.618 ± 0.005 | 1.624 |
| Third order | 0.3 | (0.0011 ± 0.0002)<br>1.019 ± 0.000 | 0.0264 ± 0.0003<br>1.268 ± 0.006 | 0.0311 ± 0.0002<br>1.378 ± 0.004 | 0.0340 ± 0.0000<br>1.464 ± 0.002 | 1.624 ± 0.010 | 1.621 |
| Bird's scheme, the very short step | 0.1 | (0.0014 ± 0.0006)<br>1.014 ± 0.003 | 0.0267 ± 0.0002<br>1.268 ± 0.001 | 0.0315 ± 0.0001<br>1.380 ± 0.002 | 0.0343 ± 0.0000<br>1.464 ± 0.002 | 1.620 ± 0.004 |  |

The growth rate of the vortices, in a thousand mean collision times: how many times they grow by the factor $e$.

| Method | $\zeta$ | 1.5 | 1.9 | 2.1 | 2.3 |
|---|---|---|---|---|---|
| Bird's scheme | 0.3 | none | 0.71 ± 0.06 | 1.05 ± 0.06 | 1.40 ± 0.03 |
| Nanbu's scheme | 0.3 | none | 0.85 ± 0.00 | 1.20 ± 0.03 | 1.61 ± 0.04 |
| Second order | 0.3 | none | 0.66 ± 0.07 | 1.07 ± 0.05 | 1.46 ± 0.03 |
| Third order | 0.3 | none | 0.63 ± 0.10 | 1.03 ± 0.06 | 1.39 ± 0.00 |
| Bird's scheme, the very short step | 0.1 | none | 0.64 ± 0.05 | 1.14 ± 0.04 | 1.22 ± 0.03 |


- **The run at a very short step has vortices where the viscosity says.** No vortices at the speed 1.5, vortices at 1.9, 2.1 and 2.3, and a critical speed of 1.620 ± 0.004, against the estimate of 1.628 (Section 7). There is one ring of vortices between the mirrors, one gap high, as the linear theory has it.
- **Bird's scheme and the second and third order at $\zeta=0.3$ have the vortices of the very short step.** Their critical speeds are 1.609, 1.618 and 1.624, within 0.7% of it and of what they are to give. Where there are vortices, their strengths are within 1.1% for Bird's scheme and the third order and within 2.6% for the second order, and their torques within 0.7%.
- **Nanbu's scheme has them too soon and too strong.** Its critical speed is 1.558, 3.8% below that of the very short step, where its viscosity, 4.6% too small, says 5.7% below. Its vortices are 12, 7 and 6% too strong at the three speeds: as the square of the strength grows with the speed above the critical one, its own critical speed makes them 11, 6 and 5% stronger, and the one it is to give 15, 9 and 7%. Without vortices, at 1.5, it passes 3.6% less torque. With them its torque is that of the other methods to 0.1% at 2.1 and 2.3: stronger vortices carry what the smaller viscosity does not.
- **The growth rate is the least sure of the four numbers.** It is read from the few stretches in which the vortices grow from a tenth to a half of their strength, and Bird's scheme at $\zeta=0.3$ is 8% below and 15% above the same scheme at the very short step. Nanbu's scheme is above the very short step at all three speeds, by 5 to 33%. The errors in the table, of two runs, are too small.
- **When the vortices begin is left to chance.** At the speed 1.9, where they grow slowest, they were at nine tenths of their strength after 5 100 mean collision times in one case and after 11 600 in another. A first run of the test, of 12 000 mean collision times, ended with the vortices of the very short step at 1.9 still growing, which gave that run a critical speed of 1.80. So the test now says when a run was not long enough (Section 7), and runs for 20 000: in this result no run is marked.
- **Without vortices the second and third order pass more torque than their viscosity says:** at the speed 1.5, 0.7% and 0.5% more than the very short step, where 0.2% and 0.1% are expected, and Bird's scheme is within 0.1%. Test 9 does not show it. A cell has 42 particles here and 500 there, and its number density is a mean over 200 steps here: which of the two it is has not been looked into.
- **The cells are large enough.** In 96 thousand million collisions of each method the third order paired 11 particles with their kin, and no method counted anything else. Some 1 300 pairs of each method were faster than the bound of the collision rate.

### Tests 7, 12 and 13, as built

These are the tests of a mixture, in `crates/tests`: the first tests of H-DSMC for several gases (Section 3, the method for a mixture). Test 7 is one cell and runs in a browser as the other tests of one cell do. Tests 12 and 13 are flows and are run ahead of time: forty minutes for the two files of Test 12 and an hour for Test 13, on a laptop of ten processors.

**The gas** is argon and helium as Maxwell molecules that scatter evenly in all directions (`crates/tests/src/mixture.rs`). Argon is the gas 0 and helium the gas 1. The units are those of the other tests, set for the mixture in equal parts: the mean mass of a molecule is one, the temperature and the number density are one, and a molecule has one collision in a unit of time on average.

- **The masses** are in the ratio of the atomic masses, 39.948 to 4.0026: 1.8179 and 0.1821.
- **The collision rates of the three pairs**, $\kappa_{st}=(\sigma_Tc_r)_{st}$, do not depend on the speed for Maxwell molecules. Their ratios are those of the collision rates of variable hard spheres with the diameters and exponents of Bird's tables (argon 4.17, helium 2.33 in units of $10^{-10}$ m, $\omega$ = 0.81 and 0.66), at the 200 K of Test 12: $\kappa_{11}=0.8471$, $\kappa_{12}=1.1778$, $\kappa_{22}=0.7974$. Two unlike atoms meet more often than two like ones because the light helium is fast.
- **What is exact for this gas.** The drift between the two gases decays at $\nu_D=\kappa_{12}\,n\,(x_1m_1+x_2m_2)/(m_1+m_2)$: 0.5889 in equal parts, 1.0705 in argon and 0.1073 in helium, ten times slower. The diffusion coefficient is $D_{12}=kT(m_1+m_2)/(n\,m_1m_2\,\kappa_{12})=5.129$ whatever the shares, and a difference of temperature drives no diffusion. The stress of each gas obeys two linear equations,

  $$\frac{d\sigma_s}{dt}=-\sum_t\kappa_{st}n_t\big[\mu_t(2-\mu_t)\,\sigma_s-\mu_t^2\,\sigma_t\big]+\dots,\qquad\mu_t=\frac{m_t}{m_s+m_t},$$

  which give the viscosity of the mixture, 2.452 in equal parts, and what a step of each method makes of it: the factor $(x/2)(1+r)/(1-r)$ of Tests 5 and 6 on each of the two rates at which the stress relaxes. A check runs the stress of the two gases in one cell against these equations for each method.
- **The levelled rate** of Section 3 is $\mu=1.0124$ in equal parts (argon sets it; helium is given 2.5% of dummy collisions among its own atoms), and $\kappa_{12}n=1.1778\,n$ where one gas is a trace in the other.

**What is open about the gas** is in Section 11, item 2: the article names argon and helium and says nothing of how they collide.

| Test | The gas | Runs | What is run |
|---|---|---|---|
| 7 | One cell of 40 000 particles in equal parts, the argon drifting at 0.2 and the helium at $-0.2\,m_1/m_2$, for 5 mean collision times. For the file of `results`, 200 000 particles | 4; 96 for the file | Each method at each step |
| 12 | A cylinder of the radius 50 (43 mean free paths of the argon, 13 of the helium), filled to its axis, whose wall is set to one thermal speed at the time zero. 200 000 particles in 100 shells of one width, one layer, for 800 mean collision times | 16 | Each method at each step, with Strang's splitting; Bird's scheme at $\zeta=0.05$ as the very short step |
| 12, fast | The same in a cylinder of the radius 20 whose wall is set to 3.635 thermal speeds, the speed of the article's wall. 200 000 particles in 160 shells, for 160 mean collision times. A step is $\zeta/(\kappa_{12}n_{wall})$ with $n_{wall}=6.865$ | 8 | The same |
| 13 | A tube 400 long between two mirrors, argon in one half and helium in the other. 160 000 particles in 200 cells, for 4800 mean collision times | 16 | The same |

- **A step of the collision fraction $\zeta$** is $\zeta/\mu$ long in Test 7, $\zeta/(\kappa_{12}n)$ in Test 13 and $\zeta/(\kappa_{12}n_{wall})$ in Test 12, with $n_{wall}=1.284$ the number density at the wall at the end: in each test $\zeta$ is the largest collision fraction that a cell of H-DSMC has. The baselines are run at the same time step.
- **Test 7, what is measured.** The drift between the two gases, the difference of their mean velocities, over that at the start, along the run; and the rate at which it decays, from the slope of its logarithm while a fifth of it or more is left. What a method is to give: after each step it leaves of the drift what its order leaves of $e^{-x}$ at $x=\nu_D\Delta t$, so the rate is $-\ln r(x)/x$ times the exact one. The result also has, as lines, the diffusion coefficient that this gives each method in a flow, $(x/2)(1+r)/(1-r)$: a prediction, for Test 13.
- **Test 13, the equation of diffusion** is that of the article's card, $\partial c/\partial t=\partial/\partial x(D\,\partial c/\partial x)$ for the share of argon $c$, between ends that nothing passes. For this gas $D$ is the same all along the tube, and from the start of the test $c=\frac12+\sum_k a_k\cos(k\pi x/L)\,e^{-D(k\pi/L)^2t}$ with $a_k=(2/k\pi)\sin(k\pi/2)$.
- **Test 13, what is measured.** The first mode of the share of argon, $a_1$, at 40 times of the run: half the difference between the mean of $\cos(\pi x/L)$ over the atoms of argon and over those of helium. No cells are in it. The diffusion coefficient of the run is $-(L/\pi)^2$ times the slope of $\ln a_1$, read after the first fifth of the run, when the higher modes are gone. And the share of argon along the tube at a quarter, a half and the end of the run, in 40 layers.
- **Test 13, the gas swings, and places are counted in atoms.** Helium goes into the argon before the argon goes into it, so the pressure rises on the side of the argon, and the gas of the tube swings from end to end as a sound wave for the whole of the run. In a tube 200 long the first mode of the number density swings by 0.027 with a period of 330, and early on some cells are 28 to 43% above the mean. A tube of glass is millions of mean free paths long and has none of it; the tube of the test is 290 of the argon's and 85 of the helium's. The swing moves the atoms and not their order. So a place along the tube is counted in atoms: $x/L$ is the share of all the atoms that are before the place. Counted so the equation of diffusion holds as it stands to the first power of the swing, and the swing is gone from the first mode of the share of argon. The first mode of the number density is in the result to show it.
- **Test 13, what a method is to give.** A method diffuses with $D$ times $(x/2)(1+r)/(1-r)$ at $x=\nu_D(c)\,\Delta t$, and $\nu_D$ is ten times larger in argon than in helium: the equation of diffusion of a method is not linear. It is solved by finite volumes (checked against the series above), and the diffusion coefficient that the method is to show is read from the first mode of that solution as the measured one is from the gas. Along the run, the mode and the shares that a method is to give are set from the run at a very short step, moved by what the equation changes from the coefficient of that run to that of the method, as in Tests 9 and 10: the gas takes some mean collision times to begin to diffuse as the equation has it, and stays behind it by as much, whatever the method.
- **Test 12, the final state** is exact: each gas turns with the cylinder as one body at the temperature of the wall, $n_s\propto\exp(A_s r^2/R^2)$ with $A_s=m_sU^2/2kT$, 0.909 for argon and 0.091 for helium, and as many atoms of each as were filled. At the wall the argon is 2.48 times as dense as at the axis and the helium 1.10 times. The mean of $r^2/R^2$ over the atoms of a gas goes from $\frac12$ to $1/(1-e^{-A_s})-1/A_s$, and the two gases end apart by 0.0671: that mean over the argon, less that over the helium.
- **Test 12, what is measured.** At 80 times of the run: how nearly the gas turns with the cylinder, which is its angular momentum over that of the same atoms, where they are, turning with the cylinder as one body; and how far the gases have come apart, over 0.0671. The time of the spin-up is the integral over the run of what the first still lacks of 1, and the time of the separation the same of the second: for an approach that is one exponential, its time constant. At the end of the run (its last tenth), the number density and the rate of turning of each gas in 25 rings, against the final state.
- **Test 12, what the viscosity and the diffusion predict.** The article's card has "against the times that the viscosity and the diffusion coefficient predict". Those are the equations of a gas that turns slowly: the rate of turning $\Omega=v/r$ spreads inwards from the wall by the viscosity, with the gas slipping at the wall by the slip length of one gas of that viscosity (3.52), and the share of argon is driven outwards by the turning and spread by diffusion,

  $$\frac{\partial v}{\partial t}=\frac{\nu}{r^2}\frac{\partial}{\partial r}\Big(r^3\frac{\partial\Omega}{\partial r}\Big),\qquad\frac{\partial c}{\partial t}=\frac1r\frac{\partial}{\partial r}\Big[rD\Big(\frac{\partial c}{\partial r}-c(1-c)\frac{(m_1-m_2)\,\Omega^2r}{kT}\Big)\Big].$$

  They are solved by finite volumes and checked: they end as one body with the gases apart as the final state of a slow rotation has them, and twice the viscosity and the diffusion give the same at half the time. They are not exact for this test and are not used as if they were: the wall moves at a thermal speed, the gas is pressed to the wall and heated while it is sheared, and the slip is a third of the time of the spin-up in a cylinder this small. So, as in Tests 9 to 11, what a method is to give is set from the run at a very short step: the two times of that run, longer or shorter by as much as the equations make them with the viscosity and the diffusion coefficient of the step of the method.
- **Test 12 is scaled down** (Section 11, item 5). The cylinder of the article has a radius of a metre: 1190 in the units of the tests, a thousand mean free paths of the argon. Its wall moves at 3.6 thermal speeds, and the argon ends 160 000 times denser at the wall than at the axis.
- **The solver carries the gas of each particle** through both domains (`Planes::of_gases`, `Cylinders::of_gases`): a wall sends a molecule back with the thermal speed of its own mass, and what a wall or a surface exchanges with the gas is counted with the mass. With one gas of the mass one the arithmetic is as it was, to the last digit, and every result of steps 5 and 6 stands.
- **A fault in the runner was found and mended.** Where a run of one case was refused (a cell above the longest step), the runs that came after it were set down to the case after it. No result of steps 5 and 6 has a refused run, so none is changed. A check now holds the runner to it.

### What the runs of step 7 show

The files are in `results`, made by `results/make.sh`. Every number is a mean of the runs with the error of that mean.

**Test 7, argon drifting through helium** (96 runs of 200 000 particles): the rate at which the drift between the two gases decays, over the exact rate. Under each measured number, what the method is to give.

| Method | $\zeta=0.1$ | 0.3 | 0.5 |
|---|---|---|---|
| Bird's scheme | 1.0002 ± 0.0012<br>1.0000 | 0.9992 ± 0.0012<br>1.0000 | 0.9981 ± 0.0012<br>1.0000 |
| Nanbu's scheme | 1.0293 ± 0.0013<br>1.0303 | 1.1003 ± 0.0014<br>1.0989 | 1.1805 ± 0.0014<br>1.1817 |
| Second order | 1.0008 ± 0.0012<br>0.9994 | 0.9938 ± 0.0011<br>0.9942 | 0.9804 ± 0.0012<br>0.9825 |
| Third order | 1.0011 ± 0.0012<br>1.0000 | 0.9984 ± 0.0012<br>1.0003 | 1.0004 ± 0.0012<br>1.0013 |

- **H-DSMC for a mixture has the order it is built for.** Every rate is within 1.7 of its errors of what its order gives, and every point of every curve of the drift within 3.0. Nanbu's scheme lets the drift die 18% too fast at $\zeta=0.5$, the second order 2% too slowly, and the third order and Bird's scheme at the exact rate to two parts in a thousand. This is the ladder of one gas (Test 4), with the drift in the place of the stress.
- **The step is shorter than its name.** The drift decays at 0.589 where the molecules collide at 1.012, so a step of $\zeta=0.5$ is $\nu_D\Delta t=0.29$, and the errors are those of a single gas at a step of that size.
- **What this gives a flow.** A method whose step leaves the share $r$ of the drift diffuses with $(x/2)(1+r)/(1-r)$ times the diffusion coefficient of the gas. In equal parts that is 1.000, 1.003 and 1.007 for Bird's scheme at the three steps, 0.971, 0.913 and 0.855 for Nanbu's, 1.001, 1.008 and 1.025 for the second order and 1.000, 1.002 and 1.006 for the third. Test 13 is the check.
- **H-DSMC selects 1.2% more pairs than the baselines for the same collisions**: 49.0 million against 48.4 million at each step. The 0.6 million are the dummy collisions of its levelling, among the atoms of helium. Every method selects a pair in proportion to the bound of its two gases and counts it alike (Section 3), so this is the method and not the counting.
- **No collision step of any run counted anything.**

**Test 12, a mixture spun up** (16 runs): the time of the spin-up and the time of the separation, each with what the method is to give, which is set from the run at a very short step.

| Method | $\zeta$ | Time of the spin-up | Is to give | Time of the separation | Is to give |
|---|---|---|---|---|---|
| Bird's scheme, the very short step | 0.05 | 68.61 ± 0.14 |  | 170.5 ± 1.1 |  |
| Bird's scheme | 0.1 | 68.35 ± 0.19 | 68.61 | 169.5 ± 0.9 | 170.5 |
| Bird's scheme | 0.3 | 68.31 ± 0.17 | 68.58 | 169.5 ± 1.2 | 170.4 |
| Bird's scheme | 0.5 | 67.60 ± 0.24 | 68.53 | 169.6 ± 1.0 | 170.2 |
| Nanbu's scheme | 0.1 | 68.50 ± 0.18 | 69.27 | 172.3 ± 1.1 | 172.6 |
| Nanbu's scheme | 0.3 | 69.83 ± 0.22 | 70.63 | 174.8 ± 1.4 | 177.0 |
| Nanbu's scheme | 0.5 | 71.58 ± 0.18 | 72.08 | 181.2 ± 1.1 | 181.8 |
| Second order | 0.1 | 68.08 ± 0.27 | 68.60 | 169.9 ± 1.0 | 170.4 |
| Second order | 0.3 | 67.95 ± 0.17 | 68.51 | 168.5 ± 1.3 | 170.1 |
| Second order | 0.5 | 67.80 ± 0.26 | 68.32 | 170.8 ± 1.2 | 169.5 |
| Third order | 0.1 | 68.02 ± 0.19 | 68.61 | 168.7 ± 1.1 | 170.5 |
| Third order | 0.3 | 68.29 ± 0.18 | 68.59 | 169.6 ± 1.1 | 170.4 |
| The equations of a slow rotation | | 60.78 | | 147.5 | |

- **Every method at every step ends in the exact final state.** Over the last tenth of the run the gas turns with the cylinder to a part in a thousand (0.9995 to 1.0012 of the angular momentum of one body) and the gases are apart by 0.993 to 1.004 of what the final state has. The number density of each gas along the radius is that of the law of a centrifuge: of the 600 points (25 rings, two gases, 12 cases) the measured density is off by 1.1 of its errors on average and 4.0 at the worst, and beyond the three innermost rings, which hold few atoms, by no more than 0.7% for argon and 0.3% for helium. At the wall the argon is 1.470 of what was filled, where the law says 1.469, and the helium 1.042, where it says 1.043. The spin-up is the faster of the two by 2.5.
- **Nanbu's scheme is the slower in both, by about what its viscosity and its diffusion say.** At $\zeta=0.5$ it takes 4.3% longer to spin up than the run at a very short step, where 5.1% is predicted, and 6.3% longer to separate, where 6.6% is. At $\zeta=0.3$: 1.8% (3.0%) and 2.5% (3.9%).
- **Bird's scheme and the second and third order are not told from the run at a very short step, nor from one another**: within 1.5% of it in the spin-up and 1.1% in the separation, where they are to be within 0.4% and 0.6%.
- **The separation is as predicted**: the 11 times are within 1.3 errors of what they are to give, with the scatter of the run at a very short step counted in.
- **The spin-up is below what is predicted in all 11 cases**, by 0.4 to 1.4%, 0.8% on average, and by 1.1 to 3.3 errors with the scatter of the run at a very short step counted in. Two things are in it, and neither is the order of a method.
  - *The run at a very short step of this file came out high.* To look into it, a second set of 16 runs with other seeds was made, of Bird's scheme alone (not in `results`): 68.23 ± 0.15 at $\zeta=0.025$, 67.97 ± 0.16 at 0.05 and 68.40 ± 0.19 at 0.1. So the step does not matter below 0.1, as it must not, and the five measurements of Bird's scheme at steps of 0.1 and less have a mean of 68.31: the 68.61 of the file is two of its errors above that. The five scatter by 0.23 where their errors say 0.17, so the errors of this test may be a little too small. Against 68.31 the methods are below what they are to give by 0.4% on average.
  - *The prediction is no better than that.* The equations of a slow rotation give 60.8 where the gas takes 68.6, and 147.5 where it takes 170.5: they are off by 11 and 14%, as Section 7 says they must be for a wall at a thermal speed. A change of 5% that is predicted with equations that are a tenth off is predicted to half a percent.
- **So the test confirms the prediction to half a percent of the two times, and no better.** That is enough to show the error of Nanbu's scheme at $\zeta=0.3$ and 0.5, and not enough to show that of the second order, 0.4% at $\zeta=0.5$. A test that is to show it would need a slower wall, for which the equations hold better, and more runs.
- **The cells are large enough.** In 1.3 to 1.5 thousand million pairs of each case the third order paired 74 particles with their kin and left 14 odd numbers odd, in the innermost shells, which hold 20 to 100 particles; no other method counted anything. For the same collisions H-DSMC selected 1.8% more pairs than the baselines, the dummy collisions of its levelling.

**Test 12 at the speed of the article's wall** (8 runs, `test-12-fast.json`): the cylinder of the radius 20 whose wall moves at 3.635 thermal speeds. The gas at the end of the run at a very short step, in 6 of its 23 rings, over what was filled, beside the law of a centrifuge:

| Radius | Argon | The law | Helium | The law |
|---|---|---|---|---|
| 0.4 | 0.0004 ± 0.0002 | 0.0001 | 0.518 ± 0.003 | 0.517 |
| 10.1 | 0.0016 ± 0.0001 | 0.0016 | 0.699 ± 0.001 | 0.700 |
| 14.4 | 0.0393 ± 0.0003 | 0.0393 | 0.967 ± 0.001 | 0.967 |
| 17.1 | 0.475 ± 0.001 | 0.475 | 1.241 ± 0.001 | 1.240 |
| 18.8 | 3.151 ± 0.001 | 3.152 | 1.499 ± 0.001 | 1.498 |
| 19.6 | 7.974 ± 0.002 | 7.974 | 1.645 ± 0.001 | 1.646 |

And the two times:

| Method | $\zeta$ | Spin-up | Is to give | Separation | Is to give |
|---|---|---|---|---|---|
| Bird's scheme | 0.05 | 16.876 ± 0.014 | | 31.22 ± 0.07 | |
| Bird's scheme | 0.1 | 16.861 ± 0.015 | 16.876 | 31.28 ± 0.04 | 31.22 |
| Bird's scheme | 0.3 | 16.876 ± 0.025 | 16.875 | 31.22 ± 0.06 | 31.22 |
| Bird's scheme | 0.5 | 16.874 ± 0.017 | 16.876 | 31.18 ± 0.06 | 31.22 |
| Nanbu's scheme | 0.1 | 16.904 ± 0.024 | 16.896 | 31.24 ± 0.05 | 31.28 |
| Nanbu's scheme | 0.3 | 16.925 ± 0.017 | 16.938 | 31.16 ± 0.03 | 31.38 |
| Nanbu's scheme | 0.5 | 16.986 ± 0.016 | 16.981 | 31.18 ± 0.05 | 31.49 |
| Second order | 0.1 | 16.885 ± 0.010 | 16.876 | 31.21 ± 0.05 | 31.22 |
| Second order | 0.3 | 16.890 ± 0.015 | 16.875 | 31.20 ± 0.07 | 31.22 |
| Second order | 0.5 | 16.862 ± 0.021 | 16.875 | 31.18 ± 0.04 | 31.22 |
| Third order | 0.1 | 16.886 ± 0.010 | 16.876 | 31.22 ± 0.04 | 31.22 |
| Third order | 0.3 | 16.873 ± 0.012 | 16.875 | 31.19 ± 0.03 | 31.22 |
| The equations of a slow rotation | | 14.02 | | 19.27 | |

- **This is the separation of the article.** The argon ends in a layer at the wall: half of it lies within 0.6 of the wall, the outermost 3% of the radius, and it is 160 000 times denser at the wall than at the axis. The helium is spread through the whole cylinder, 3.3 times denser at the wall than at the axis. The measured gas is the law of a centrifuge from the axis to the wall: the 550 points of the 12 cases (23 rings, two gases) are off by 1.0 of their errors on average and by 4.4 at the worst.
- **Every method at every step ends in it.** Over the last tenth of the run the gas has 1.0000 to 1.0004 of the angular momentum of one body, and the gases are apart by 0.9989 to 1.0006 of what the final state has. Out to the radius 5 there is next to no argon (a handful of atoms in a ring), and what is measured of it there is their scatter.
- **At this speed the methods are not told apart, and the reason is the wall.** A step is set by the layer at the wall, which is 6.9 times as dense as the gas that was filled. The rest of the cylinder is then at a seventh of the collision fraction of the wall or less, where every method is near the gas. Bird's scheme and the second and third order have the two times of the run at a very short step, within 0.1% and 0.2%. Nanbu's scheme at $\zeta=0.5$ spins up 0.65% more slowly, as its viscosity says (16.986 where 16.981 is predicted).
- **The equations of a slow rotation fail here, as they must.** They give 14.0 and 19.3 where the gas takes 16.9 and 31.2. What they make of the diffusion of a method is wrong too: Nanbu's scheme is predicted to separate 0.9% more slowly at $\zeta=0.5$ and does not (31.18 ± 0.05 against 31.49). The result says that these predictions are a rough guide at this speed; the final state is what the test is held against.
- **Levelling costs most here.** The layer at the wall is nearly all argon with a little helium in it, which sets the rate of the cell: 13.0% of the pairs of H-DSMC are dummy ones, and for the same collisions it selects 14.9% more pairs than Bird's scheme (301 against 262 million in each case).
- **The cells are large enough**: the third order paired 19 particles with their kin and left one odd number odd, in 600 million pairs; no other method counted anything, and no run was refused. The 12 cases take 12 minutes.

**Test 13, two gases left to mix** (16 runs): the diffusion coefficient of each run, from the decay of the first mode of the share of argon, over that of the gas. Under each measured number, what the method is to give: the equation of diffusion with the coefficient of its step.

| Method | $\zeta=0.1$ | 0.3 | 0.5 |
|---|---|---|---|
| Bird's scheme | 0.9995 ± 0.0030<br>1.0002 | 1.0007 ± 0.0026<br>1.0020 | 1.0060 ± 0.0030<br>1.0055 |
| Nanbu's scheme | 0.9727 ± 0.0026<br>0.9750 | 0.9228 ± 0.0017<br>0.9248 | 0.8771 ± 0.0018<br>0.8743 |
| Second order | 1.0016 ± 0.0024<br>1.0007 | 1.0060 ± 0.0026<br>1.0064 | 1.0214 ± 0.0028<br>1.0189 |
| Third order | 1.0000 ± 0.0026<br>1.0002 | 1.0037 ± 0.0026<br>1.0018 | not run |
| Bird's scheme, the very short step, 0.05 | 0.9963 ± 0.0025<br>1.0001 | | |

- **The gas diffuses with the coefficient of Test 7.** The run at a very short step and Bird's scheme at $\zeta=0.1$ have it to 0.4% and 0.05%, each within 1.5 of its errors. Nothing is fitted: the coefficient is that of the exact rate at which the drift decays in one cell.
- **Every method at every step diffuses as its step says**: the 12 coefficients are within 1.6 of their errors of what they are to give. So what Test 7 measured in one cell predicts the mixing in a tube, method by method, and with a coefficient that changes along the tube: the error of a step is ten times larger in the argon than in the helium.
- **At $\zeta=0.5$ Nanbu's scheme mixes 12.3% too slowly, the second order 2.1% too fast and Bird's scheme 0.6% too fast**, where 12.6%, 1.9% and 0.55% are predicted. The second order is 6 times nearer than Nanbu's scheme, and it is not nearer than Bird's: it is farther, by 1.5% ± 0.4%. The third order at $\zeta=0.3$ is within 0.4% ± 0.3%, as Bird's scheme is.
- **Along the run** the first mode of every method follows what it is to give, to 0.4% in the first half of the run and to 1.1% at its end, where a fifth of the mode is left. With the scatter of the run at a very short step counted in, that is 3.5 errors at the most, of 440 points. That run is the one that scatters: it ends 0.75% above the equation of diffusion, 2.4 of its errors, and every method is set from it. The share of argon along the tube, at a quarter, a half and the end of the run, is within 0.008 of the equation for Bird's scheme and the second and third order up to $\zeta=0.3$, and off by up to 0.039 for Nanbu's scheme at $\zeta=0.5$, as it is to be.
- **The gas takes a little time to begin.** At a tenth of the run the first mode of the run at a very short step is 0.15% above the equation of diffusion, five of its errors: the lag of the first mean collision times. It was 1% in a tube half as long.
- **The gas swings.** The first mode of the number density swings by 0.016 for the whole of the run. Counted in atoms, the share of argon shows none of it.
- **The cells are large enough**, also for the second order at $\zeta=0.5$, which a cell of 200 particles refused in the first runs of this test: with 800 particles a cell no run was refused and no step counted anything.
- **Levelling costs more here than in Test 7.** Where the tube is nearly all argon or all helium, a few atoms of the other gas set the rate of the cell (Section 11, item 2), and 10.6% of the pairs of H-DSMC are dummy ones, against 1.2% in equal parts: for the same collisions it selects 11.8% more pairs than Bird's scheme, 6.55 against 5.86 thousand million in each case.

**What a mixture costs each method.** The pairs that a method selects for the same collisions, counted alike in every method (Section 3), and its processor time, both over those of Bird's scheme. The pairs are of the files of `results`; the time is of one method alone at $\zeta=0.3$ on a machine that does nothing else, the least of two or three times over.

| | Pairs selected: H-DSMC | Time: Nanbu's scheme | Time: second order | Time: third order |
|---|---|---|---|---|
| Test 7, one cell in equal parts (timed with 400 000 particles) | 1.012 | 1.15 | 1.62 | 1.65 |
| Test 12 at one thermal speed | 1.018 | | | |
| Test 13, the tube | 1.118 | 1.00 | 1.12 | 1.14 |
| Test 12 at the speed of the article's wall | 1.149 | 1.00 | 1.03 | 1.05 |

- **H-DSMC selects more pairs than Bird's scheme in every mixture**, by its levelling: 1 to 2% where the gases are in like shares, 12 to 15% where cells are nearly all one gas. Nanbu's scheme selects as many as Bird's. An earlier count had H-DSMC 9 to 14% below the baselines: that was the baselines counted with one bound for all pairs, and not the method (Section 11, item 2).
- **In processor time H-DSMC costs more than its pairs say where the collision step is all there is.** In one cell of 400 000 particles, with no flights and no sorting, a step of the second order takes 1.6 times as long as one of Bird's scheme. That is not the mixture: in one cell of 4 million particles of one gas the run takes three times as long. A step of H-DSMC keeps the list of the particles of each group and of those that have met, and in a cell too large for the processor's fast memory that is what a step costs.
- **In a flow the difference is small.** With 800 particles in a cell, and the flights, the walls and the sorting to pay for as well, the second and third order take 12 and 14% more time than Bird's scheme in the tube, nearly all of it their 12% more pairs, and 3 to 5% more in the fast cylinder, where the flights along curved paths are most of the work. In one gas between two cylinders it was a tenth (Test 9).
- **So at the same step H-DSMC is the dearer method, by a few percent to a seventh in these flows**, and in none of them is it the nearer one.

**What step 7 shows.** The method carries over to a mixture with its order kept: in one cell the drift of two gases decays as the series of each order says, to a part in a thousand. And a mixture says of flows what one gas said in steps 5 and 6. The diffusion coefficient that a method gives a flow is that of the gas times $(x/2)(1+r)/(1-r)$, as its viscosity and its heat conduction were, and the mixing in a tube and the times of a spun-up mixture follow from it. In none of the three tests is H-DSMC nearer than Bird's scheme at the same step: the second order is 6 to 9 times nearer than Nanbu's scheme at $\zeta=0.5$, the third order ties with Bird's, and Bird's is as near as either or nearer. At the speed of the article's wall the gases part as the law of a centrifuge says, with every method, and there the methods are not told apart at all. And a mixture costs H-DSMC what one gas did not: the levelling, 1 to 15% more pairs than Bird's scheme for the same collisions.

### Test 15, as built

Test 15 is one cell of Maxwell molecules so large that it is the whole gas: 4 million particles as it stands, taken through twenty steps of $\zeta=0.3$ on 1, 2, 4 and 8 processors (`processors` in a request). It is run ahead of time and takes half a minute. In a browser it is refused: a page has one thread.

**What is measured** is the time of a collision step, in milliseconds: the median of the steps of a run after its first two, which make room for what a step keeps, and the mean of that over the runs. This is the one test whose numbers a seed does not fix: they belong to the machine and the moment. The gas is fixed by the seed as in every test, and the test fails if the gas after its steps is not the same, to the last digit, on every number of processors.

**The step of H-DSMC on several processors** is a second step of the core, `SideBySide` (`crates/hdsmc/src/side_by_side.rs`). It is the method of Section 3 with nothing changed: the same shares, the same collisions in each round, drawn as the step of the other tests draws them. What differs is how the pairs are found.

- **The particles that leave a group are picked together.** The step of the other tests takes them out of a list one at a time. Here every member of the group is picked or not by a coin of its own, with a probability a little above the share that is wanted; the picked are thrown into boxes, each box is shuffled, and the boxes are laid end to end. The front of that row, as long as is wanted, is a random set in a random order: every two particles are as likely to be paired as any other two. If fewer were picked than are wanted, once in some thousand million times, it is done again.
- **No particle is in two pairs of a round**, since a round takes its particles from the groups below it and puts them into its own, which it does not draw on. So the collisions of a round are made at once, in runs of 4096 pairs.
- **Every run has random numbers of its own**, set by its place and not by the thread that works on it. A seed gives the same gas on any number of processors. It does not give the gas of the step of the other tests with that seed.
- **Particles that have met are kept apart**, as in Section 3: the pairs of a round are looked through at once, and a pair of two that have met changes partners with another pair of its round.
- **A cell of fewer than 16 384 particles, and a cell of a mixture, is handed to the step of the other tests** as it is.
- **The threads** are started once a step and wait for work by turning in place. Two collisions that are made at once write to the same cell, which is the one `unsafe` code of the solver (`crates/hdsmc/src/at_once.rs`): it is sound for as long as no particle is in two pairs that are made at once, and a step can be asked to check just that.

**Bird's scheme on several processors** is `BirdInBatches`, in the baselines (Section 4). Its pairs are drawn at once, sorted into batches by one processor, and the pairs of a batch are made at once. It is there so that H-DSMC is held against the best that Bird's scheme does on the same processors, and not only against Bird's scheme on one.

**What each time is held against.** `exact` is the time of a step of Bird's scheme on one processor, with its pairs made one after another. The lines give the time of each order with the step of the other tests, which makes its collisions one by one. H-DSMC of the first order is Nanbu's scheme: its one round holds all of its collisions.

### What the runs of step 8 show

The files are in `results`, made by `results/make.sh` on a laptop of ten processors, four fast and six slow, that did nothing else. Another machine gives other times.

**One cell of 4 million particles at $\zeta=0.3$**: the time of a step in milliseconds, in 5 runs. The errors of the means are 0.2 at the most, and 0.6 for the second order on one processor.

| | On 1 processor | 2 | 4 | 8 | 10 |
|---|---|---|---|---|---|
| Bird's scheme, one pair after another | 16.6 | | | | |
| Bird's scheme, its pairs in batches | 18.2 | 10.6 | 6.8 | 6.1 | 6.1 |
| First order (Nanbu's scheme) | 18.6 | 10.0 | 5.8 | 4.8 | 4.7 |
| Second order | 19.9 | 10.8 | 6.4 | 5.4 | 5.7 |
| Third order | 21.0 | 11.6 | 6.8 | 6.0 | 6.5 |

At $\zeta=0.1$ and 0.5 the times are a third and five thirds of these, and the methods stand as they do here.

**By the size of the cell**, at $\zeta=0.3$ on 4 processors. The cell of 100 000 is of a run that is not kept in `results`.

| Particles | Bird's scheme on 1 | Bird's in batches on 4 | Second order on 4 | Third order on 4 |
|---|---|---|---|---|
| 100 000 | 0.17 | 0.12 | 0.26 | 0.28 |
| 400 000 | 0.70 | 0.37 | 0.47 | 0.51 |
| 4 000 000 | 16.6 | 6.8 | 6.4 | 6.8 |
| 10 000 000 | 43.8 | 21.2 | 16.4 | 17.8 |

- **Against Bird's scheme on one processor, the step of H-DSMC is 2.6 times as fast on four processors and 3.1 times on eight**, for the second order in a cell of 4 million, and 2.4 and 2.8 times for the third.
- **Bird's scheme has that use too.** The card of the test says that its pairs have to be made one after another, because a later pair may hold a particle of an earlier one. Most do not: at $\zeta=0.3$ a quarter of the pairs of a step hold a particle of an earlier pair (9% at 0.1, 37% at 0.5), and the pairs of a step fall into 9 batches of which no particle is in two pairs (7 and 11). Made batch by batch, Bird's scheme takes 6.8 ms on four processors, where the second order takes 6.4 and the third 6.8.
- **So the advantage of H-DSMC over Bird's scheme on the same processors is small on this machine**: 7% on four processors and 14% on eight for the second order, and nothing on four and 3% on eight for the third.
- **It grows with the cell, and turns against H-DSMC in a small one.** In 10 million particles the second order is 1.3 times as fast as Bird's scheme in batches on four processors and 1.4 times on eight. In 400 000 Bird's scheme in batches is the faster by a quarter, and in 100 000 by a factor of two: there no step of H-DSMC on any number of processors is as fast as Bird's scheme on one. The reason is in what each has to do before its collisions. Bird's scheme sorts its pairs by going through a table of all the particles at random places, on one processor: 1.7 ms of a step in 4 million particles, and 10 ms in 10 million, where the table no longer fits in the fast memory of a processor. H-DSMC picks its particles by going through each group in order, on all processors, which costs more than the sorting in a small cell and less in a large one.
- **On one processor every step that is laid out for several is slower than Bird's scheme**: by 10% for Bird's scheme in batches, and by 12, 20 and 26% for the three orders.
- **The step of the other tests is not made for a cell this large.** It takes 65.8 ms for the second order, four times Bird's scheme, where the step side by side takes 19.9 on the same one processor. The cost was never in the method: it is in taking the particles out of lists one at a time, at places all over the memory. In the cells of a flow, of some hundreds of particles, the lists are in the fast memory and the step of the other tests is the right one (Section 7, what a mixture costs each method).
- **The first order is the fastest on several processors**, by a tenth over the second and a fifth over the third. What is shared out is the round, and the first order has one.
- **The processors of this machine are not alike.** From four to eight the steps gain a tenth to a sixth, and from eight to ten nothing: the six slow processors add little, and every collision reads and writes two particles at random places of 96 megabytes, which the processors share. The collisions alone are three times as fast on four processors as on one.
- **The gas is the same on every number of processors**, in every run of every file, no two particles that had met were paired, and no cell was too small.

**What these runs do not show.**

- **A machine of many like processors, or a graphics processor** (Section 11, item 6). What the parts of a step suggest, and no more than suggest: one processor alone does a tenth of the step of Bird's scheme in batches (the sorting) and about a fortieth of the step of H-DSMC (the draws of the rounds), so the first could gain a factor of ten at the most and the second forty. That limit is of this way of sorting and not of Bird's scheme. A sorting that every processor shares was built too: every pair writes its place to its two particles, a particle keeps the lowest, and a pair is made if both its particles kept its place. On four processors it was as fast as the sorting by one, and on six to ten slower, the processors writing to one table.
- **A flow.** A flow has many cells, and the cells of a step do not wait for one another in any scheme: its collisions are shared out cell by cell, for Bird's scheme as for H-DSMC, and a cell of some hundreds of particles is far below the size where anything here pays. The use of this step is one cell too large for one processor: a gas with no flow in it.

**What step 8 shows.** The collisions of a round of H-DSMC can be made at once, and made so they are: the same gas on any number of processors, at 2.6 to 3.1 times the speed of Bird's scheme on one processor in a cell of 4 million. But the pairs of Bird's scheme can be made at once too, in a handful of batches, and then the two are close: on this machine the second order is 7 to 14% ahead in a cell of 4 million particles and 30 to 40% in one of 10 million, and behind in one of hundreds of thousands. The card of Test 15 says that if the method has an advantage over Bird's, it is this one. On a laptop it is that much, in one cell of millions of particles, which a flow does not have. Whether it is more on a machine of many processors is not shown (Section 11, items 6 and 15).

### Tests 16 and 17, as built

Both tests make the runs of earlier tests again, by the code of those tests, with other methods and at longer steps. A request says which run with `like_test`, and the result is laid out as that test lays it out. Neither is run in a browser.

**Test 16, the exact weights in a flow**, is Test 5, 9 or 11 (`like_test`; 5 if the request says nothing) with the exact weights as a fifth method. The exact weights are the step of H-DSMC with another table of probabilities (Section 4), so nothing was added to the solver: the tests of a flow are told to take them, and to cut them where the densest cell needs.

- **The sheared gas of Test 5** at $\zeta$ = 0.1, 0.3, 0.5, 1 and 2, each method at the steps that it takes. There are 400 000 particles, 2000 in a cell, four times those of Test 5, and 16 runs of the shear wave.
- **The cylinders of Test 9** as that test has them, and a second run of Bird's scheme and the exact weights alone at $\zeta$ = 1 and 2, with 2000 particles in a cell, at two of the four speeds. In variable hard spheres a step of the collision fraction $\zeta$ is half as long as with Maxwell molecules, counted in mean collision times of the gas at the wall: $\zeta=2$ is one mean collision time.
- **The vortices of Test 11** as that test has them, at $\zeta=0.3$.

**The cells set how long a step the exact weights can take.** At a long step they have many groups, and a group that holds a particle now and then cannot be filled as the step asks (Section 11, item 1): the step counts it. With 500 particles in a cell the sheared gas counted 0.35 in a thousand collisions at $\zeta=1$ and 1.4 at $\zeta=2$, which fails a run; with 2000 it counted 0.07 and 0.22. A step of $\zeta=4$ in variable hard spheres would take some 1700 groups, and the cells of Test 11 hold 42 particles each, too few for a long step: neither is run. At $\zeta=0.3$ the cells of Test 11 are too small as well, by a little: the exact weights counted 1.7 in a thousand collisions there, the result says so, and it is set beside the others with that said (below).

**The time relaxed Monte Carlo method** is a fourth baseline, `TimeRelaxed` in `crates/baselines`, of any order. A request names it `trmc-1`, `trmc-2` and so on. The Wild sum writes the gas after a step as $(1-\tau)\sum_k\tau^k f_k$ with $\tau=1-e^{-\zeta}$, where $f_0$ is the gas before the step and a particle of $f_n$ is what a collision leaves of a particle of $f_k$ and one of $f_{n-k-1}$. The scheme of the order $m$ keeps the terms up to $f_m$ and puts a gas in equilibrium in the place of the rest:

$$f(t+\Delta t)=(1-\tau)\sum_{k\le m}\tau^k f_k+\tau^{m+1}M.$$

- **The numbers.** The particles of a cell are shared out among $f_0$ to $f_m$ and the gas in equilibrium, each number rounded up or down at random.
- **The collisions** are laid out from the highest order down and made from the first order up, each taking its two particles at random from those that the lower orders have made. Both particles that a collision leaves are of its order. For the first order this is Nanbu's step on a share of the cell.
- **The gas in equilibrium.** The particles to be replaced are given velocities drawn from a normal distribution, moved and stretched so that together they keep the momentum and the energy that they had.
- **It is for one gas**, and a mixture is refused.

**Where it is from.** The paper of Pareschi and Russo (SIAM J. Sci. Comput. 23, 1253, 2001) could not be opened. The scheme was built from two later texts by its authors that could: Pareschi's lecture of 2010 (Monte Carlo methods for integro-differential equations, Malaga), which has the scheme, its weights and the steps of the first and second order, and the paper of Trazzi, Pareschi and Wennberg (SIAM J. Sci. Comput. 31, 1379, 2009), whose Algorithms 4.2 and 4.3 are the sharing out and the collisions above, for any order. That paper calls the weights $(1-\tau)\tau^k$ and $\tau^{m+1}$ the simplest possible choice: if the paper of 2001 has others, they are not built (Section 11, item 11).

**Three things are this code's and not theirs.**

- *No two of one family.* Their listing hands the particle that a collision leaves over to the next collision that asks for one of its order. Built so, the two particles that one collision left were made to collide again, which is one collision and not two, and the third order left 0.5729 of a stress at $\zeta=1$ where the scheme leaves 0.5683, against an error of 0.0010. Here a collision is not given two particles that have a collision of this step in common, and the third order leaves what the scheme says.
- *The odd particle.* Where a number of particles of $f_n$ is odd, a coin says whether one pair more is made. Where the particle is asked of an order that is due none of its own, the pair is made whole, and so in very small cells a few pairs too many are made: 0.24% too many by the third order at $\zeta=0.1$ in cells of 125 particles, and none that can be seen in cells of 500, where the pairs of every order are within 0.05% of what the scheme says.
- *The draw from equilibrium* is by moving and stretching normal numbers, where they name the method of Pullin. The two draw from the same distribution. A draw that keeps the momentum of a cell exactly and changes no other particle has to give the particles replaced the momentum that they had, whichever way it is made, and so has the price in a cell of few particles that is set out below.

**What a step of the time relaxed method leaves.** Of a quantity that relaxes at the rate $\lambda$, in units of the collision rate, the term $f_k$ holds $c_k$ times what the gas held before the step, with $c_0=1$ and $c_k=c_{k-1}(k-\lambda)/k$, and the gas in equilibrium holds none. So one step leaves

$$(1-\tau)\sum_{k\le m}c_k\tau^k,$$

which with every term kept is $e^{-\lambda\zeta}$, the exact answer. A stress of Maxwell molecules has $\lambda=1/2$, and the fourth moment of the speed 1/3. This is what the method is to give in every test that takes it: Tests 1, 3, 5, 14 and 17. It is always less than the exact share: the gas comes to rest too soon. H-DSMC of the same order leaves the terms up to $m$ of the series of $e^{-\lambda\zeta}$ in $\zeta$, which is off by the first term left out. At $\zeta=0.5$, of a stress:

| | Exact | Order 1 | Order 2 | Order 3 |
|---|---|---|---|---|
| H-DSMC (order 1 is Nanbu's scheme) | 0.7788 | 0.7500 | 0.7813 | 0.7786 |
| The time relaxed method | 0.7788 | 0.7259 | 0.7611 | 0.7726 |

**In a cell of few particles it leaves a little more of a stress**, which the runs of this step found (below). The particles replaced keep their momentum together: without that the step would not keep the momentum of the cell. So what their mean velocity carries of the stress is not replaced. Of $n$ particles taken at random, each with the velocity $\mathbf c$ about that of the gas, the mean velocity $\bar{\mathbf c}$ has $\langle n\,\bar c_x\bar c_y\rangle=\tfrac1n\langle\sum c_xc_y\rangle$, one part in $n$ of their stress. The $n$ particles have $n/N$ of the stress of a cell of $N$, and so keep $1/N$ of it whatever $n$ is; one particle alone is not replaced at all, and keeps the $1/N$ that is in it. The number replaced is $N\tau^{m+1}$ rounded up or down at random, so a step leaves of a stress what the scheme says and besides it the smaller of

$$\frac1N\qquad\text{and}\qquad\tau^{m+1}.$$

In one cell of a million particles that is nothing. In a cell of 500 it is 0.002 a step, and a short step is to take away little more than that: $\zeta/2$ of a stress of Maxwell molecules. The viscosity is higher by some $2/(N\zeta)$ of itself, 4% at $\zeta=0.1$. It is counted in what the method is to give between two planes. Bird's scheme, Nanbu's and H-DSMC change the velocities two particles at a time and have nothing like it.

**What it costs.** Every other method puts $\zeta/2$ pairs to the acceptance test for each particle in a step: half a pair in a mean collision time, at any step. The time relaxed method of the order 1 puts $A_1/2$ to it, of the order 2 $A_1/2+3A_2/4$ and of the order 3 $A_1/2+3A_2/4+11A_3/12$, with $A_k=(1-\tau)\tau^k$, and replaces the share $\tau^{m+1}$ of the particles. Test 17 counts both.

**Test 17, the time relaxed method beside H-DSMC**, has two runs.

- **In one cell** (`like_test` 3, and what is run if the request says nothing). The relaxation of Test 3 from where it is farthest from equilibrium, followed to the time 5 with steps of $\zeta$ = 0.1, 0.25, 0.5, 1, 2.5 and 5, each of which divides it. Measured at that time: the fourth moment of the speed and the share of particles beyond 3.5 thermal speeds, against the exact solution, and for each particle in a mean collision time the pairs put to the acceptance test and the particles replaced. The methods are the four of every comparison, the exact weights, and the time relaxed method of the first three orders, in 32 runs of a million particles.
- **Between two planes** (`like_test` 5). The sheared gas of Test 5 as that test has it, at the same six steps, without the shear wave: the viscosity over that of the theory. The exact weights are left out: the cells of Test 5 are too small for them at a long step.

### What the runs of step 9 show

The files are in `results`, made by `results/make.sh`.

**Test 16 between two planes: the sheared gas and the shear wave of Test 5**, with 400 000 particles, 2000 in a cell, in 8 runs of the sheared gas and 16 of the wave. The viscosity over that of the theory, with what the method is to give in brackets; the errors of the means are 0.0005 to 0.0016 in the sheared gas and 0.0012 to 0.0027 by the wave.

| The sheared gas, $\zeta$ | 0.1 | 0.3 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Bird's scheme | 0.999 (1.000) | 0.998 (1.002) | 1.001 (1.005) | 1.020 (1.021) | 1.079 (1.082) |
| The exact weights | 0.999 (1.000) | 0.998 (1.002) | 1.000 (1.005) | 1.018 (1.021) | 1.075 (1.082) |
| Nanbu's scheme | 0.972 (0.975) | 0.924 (0.925) | 0.874 (0.875) | | |
| H-DSMC, second order | 0.998 (1.001) | 1.002 (1.006) | 1.014 (1.018) | | |
| H-DSMC, third order | 0.998 (1.000) | 1.000 (1.002) | | | |

| The shear wave, $\zeta$ | 0.1 | 0.3 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| Bird's scheme | 1.004 (1.000) | 1.000 (1.002) | 1.004 (1.005) | 1.019 (1.020) | 1.082 (1.080) |
| The exact weights | 1.001 (1.000) | 1.004 (1.002) | 1.006 (1.005) | 1.025 (1.020) | 1.085 (1.080) |
| Nanbu's scheme | 0.979 (0.976) | 0.928 (0.926) | 0.881 (0.877) | | |
| H-DSMC, second order | 1.002 (1.001) | 1.008 (1.006) | 1.019 (1.018) | | |
| H-DSMC, third order | 1.000 (1.000) | 1.003 (1.002) | | | |

- **The exact weights have the viscosity of Bird's scheme at every step, to two mean collision times.** The exact weights less Bird's scheme, in the sheared gas: $-0.0004$, $-0.0001$, $-0.0007$, $-0.0020$ and $-0.0040$ at the five steps, with errors of 0.0012 to 0.0019; by the wave: $-0.0039$, $+0.0036$, $+0.0019$, $+0.0061$ and $+0.0035$, with errors of 0.0026 to 0.0036. No difference is beyond 2.4 of its errors, and at the long steps the two measures have it on opposite sides.
- **Both are off by the step and by nothing else.** At $\zeta=1$ they are 2% too viscous and at $\zeta=2$ 8%: the $1+x^2/12$ of taking flight and collisions in turn, with $x=\zeta/2$, which no collision step takes away. So the groups of H-DSMC with every term kept, at a step twice as long as any order can take, give what Bird's scheme gives and no more: the ladder from Nanbu's scheme ends at Bird's, as the orders 2 and 3 said (the runs of step 5).
- **The sheared gas reads up to 0.4% under what it is to give, for every method**, as it does in Test 5 and as the run at a very short step does (0.996): the parts in a thousand that are the same in every run. With four times the particles of Test 5 they are seen above the scatter.
- **The cells were large enough.** The exact weights counted 0.07 in a thousand collisions over the run, and the other methods none.

**Test 16 between two cylinders: the torque of Test 9**, as that test has it: variable hard spheres, 100 000 particles, 500 in a cell, 8 runs, at four speeds of the inner cylinder and the steps 0.1, 0.3 and 0.5. Only the exact weights were run: the other methods are in `test-9.json`, run for run. The torque of the exact weights less that of Bird's scheme, over the torque of a slow flow, at the four speeds from the slowest:

| $\zeta$ | 0.44 thermal speeds | 0.88 | 1.21 | 1.54 |
|---|---|---|---|---|
| 0.1 | $+0.002\pm0.007$ | $+0.001\pm0.003$ | $+0.002\pm0.001$ | $+0.002\pm0.002$ |
| 0.3 | $+0.004\pm0.005$ | $+0.004\pm0.002$ | $+0.003\pm0.002$ | $+0.001\pm0.002$ |
| 0.5 | $-0.001\pm0.006$ | $0.000\pm0.002$ | $0.000\pm0.002$ | $0.000\pm0.002$ |

- **The exact weights have the torque of Bird's scheme**, where the torque itself is 0.92 to 0.97: no difference is beyond 2.1 of its errors, and their mean is $+0.0014$. The exact weights counted 0.03, 0.08 and 0.14 in a thousand collisions at the three steps.

**Test 16 between two cylinders, at long steps**: Bird's scheme and the exact weights alone at $\zeta$ = 1 and 2, with 400 000 particles, 2000 in a cell, in 4 runs at two of the speeds. The torque over that of a slow flow, with what the method is to give in brackets, set from the run at a very short step, which read 0.933 and 0.967:

| | $\zeta=1$, 0.88 thermal speeds | $\zeta=1$, 1.54 | $\zeta=2$, 0.88 | $\zeta=2$, 1.54 |
|---|---|---|---|---|
| Bird's scheme | 0.942 (0.941) | 0.976 (0.975) | 0.964 (0.964) | 1.000 (0.999) |
| The exact weights | 0.941 (0.941) | 0.978 (0.975) | 0.968 (0.964) | 1.003 (0.999) |
| The exact weights less Bird's scheme | $-0.0014\pm0.0013$ | $+0.0023\pm0.0018$ | $+0.0041\pm0.0016$ | $+0.0022\pm0.0010$ |

- **The torque rises with the step, alike for both, as the viscosity of the step says**: by 1% at $\zeta=1$ and by 3% at $\zeta=2$, which in variable hard spheres is one mean collision time.
- **At $\zeta=2$ the exact weights read 0.2 and 0.4% above Bird's scheme**, 2.3 and 2.5 of the errors, at both speeds. That is not shown to be a difference and it is not ruled out: each mean is of four runs, and between two planes at the same collision fraction the sheared gas had the exact weights 0.4% below Bird's scheme and the wave 0.3% above. If it is one, it is a tenth of what the step does to the torque. The exact weights counted 0.07 and 0.22 in a thousand collisions, and no cell was too small.

**Test 16 in the vortices of Test 11**, as that test has it: 600 000 particles, 42 in a cell, two runs at each of four speeds, at $\zeta=0.3$. Only the exact weights were run: the other lines are of `test-11.json`. The strength of the vortices in the end over the speed of the inner cylinder, the torque over that of the flow without vortices, both at the three speeds that have vortices, and the critical speed. The errors of the means, each of two runs, are 0.0003 or less for the strength, 0.006 or less for the torque and 0.002 to 0.010 for the critical speed.

| | Strength at 1.9 | at 2.1 | at 2.3 | Torque at 1.9 | at 2.1 | at 2.3 | Critical speed |
|---|---|---|---|---|---|---|---|
| Bird's scheme at a very short step | 0.0267 | 0.0315 | 0.0343 | 1.268 | 1.380 | 1.464 | 1.620 |
| Bird's scheme | 0.0270 | 0.0314 | 0.0342 | 1.272 | 1.378 | 1.463 | 1.609 |
| The exact weights | 0.0265 | 0.0309 | 0.0341 | 1.269 | 1.375 | 1.465 | 1.625 |
| H-DSMC, second order | 0.0264 | 0.0306 | 0.0337 | 1.271 | 1.371 | 1.460 | 1.618 |
| H-DSMC, third order | 0.0264 | 0.0311 | 0.0340 | 1.268 | 1.378 | 1.464 | 1.624 |
| Nanbu's scheme | 0.0299 | 0.0336 | 0.0363 | 1.286 | 1.380 | 1.466 | 1.559 |

- **The exact weights are among Bird's scheme and the two orders of H-DSMC**, in every column, and Nanbu's scheme stands apart from the four: its vortices are 6 to 12% stronger and begin at a speed 4% lower. At the speed 1.5 no method has vortices. Two runs do not tell the four apart: the critical speed of the exact weights is 1.625 with an error of 0.003, that of Bird's scheme at the same step 1.609 and at a very short step 1.620.
- **The cells were too small for the exact weights, and the result says so.** They counted 1.7 in a thousand collisions, where one is the most that passes (Section 11, item 1): 41 million pairs of two particles that had met and 120 million odd particles left odd, among 96 thousand million collisions. Nothing that can be seen is out. But this is a run above the line, and it is not put forward as more than that.

**Test 17 in one cell: the relaxation of Test 3 at the time 5**, in 32 runs of a million particles. The exact fourth moment of the speed is 14.5467 there, 0.4533 short of the 15 of a gas in equilibrium. The table has what each method measured less the exact answer; the errors of the means are 0.0013 to 0.0025. A method that had brought the gas to equilibrium outright would be at $+0.453$.

| $\zeta$ | 0.1 | 0.25 | 0.5 | 1 | 2.5 | 5 |
|---|---|---|---|---|---|---|
| Bird's scheme | $+0.001$ | $+0.002$ | $+0.003$ | $-0.001$ | $+0.001$ | $-0.001$ |
| The exact weights | $+0.001$ | $+0.003$ | $+0.001$ | $0.000$ | $0.000$ | $+0.002$ |
| Nanbu's scheme | $+0.012$ | $+0.032$ | $+0.063$ | $+0.137$ | | |
| H-DSMC, second order | $-0.003$ | $-0.003$ | $-0.001$ | | | |
| H-DSMC, third order | $+0.001$ | $-0.001$ | $0.000$ | | | |
| Time relaxed, first order | $+0.103$ | $+0.199$ | $+0.288$ | $+0.364$ | $+0.411$ | $+0.424$ |
| Time relaxed, second order | $+0.010$ | $+0.050$ | $+0.133$ | $+0.263$ | $+0.382$ | $+0.420$ |
| Time relaxed, third order | $+0.003$ | $+0.010$ | $+0.054$ | $+0.172$ | $+0.356$ | $+0.408$ |

The share of particles beyond 3.5 thermal speeds says the same: at $\zeta=0.5$ it is off by $+3.4\%$ for Nanbu's scheme, $+0.4\%$ and $-0.1\%$ for the second and third order of H-DSMC, and $+24\%$, $+11\%$ and $+4.4\%$ for the three orders of the time relaxed method, each to 0.2 or 0.3%. The gas in equilibrium has 35% more of them than the exact solution has at that time.

What the steps cost, for each particle in a mean collision time: the pairs put to the acceptance test, and after the stroke the particles replaced. Every other method makes 0.5 pairs at any step and replaces none.

| $\zeta$ | 0.1 | 0.25 | 0.5 | 1 | 2.5 | 5 |
|---|---|---|---|---|---|---|
| Time relaxed, first order | 0.431 / 0.091 | 0.345 / 0.196 | 0.239 / 0.310 | 0.116 / 0.400 | 0.015 / 0.337 | 0.001 / 0.197 |
| Time relaxed, second order | 0.492 / 0.009 | 0.459 / 0.043 | 0.380 / 0.122 | 0.227 / 0.253 | 0.036 / 0.309 | 0.002 / 0.196 |
| Time relaxed, third order | 0.499 / 0.001 | 0.490 / 0.010 | 0.447 / 0.048 | 0.312 / 0.160 | 0.059 / 0.284 | 0.003 / 0.195 |

- **Every method gives what its step says.** The fourth moment of the time relaxed method is on what the terms that it keeps of the Wild sum leave, at every order and step: of the 18 points, 17 are within two of their errors and the other within 2.7. The pairs and the particles replaced are what the scheme says to four digits. No two particles of one family were paired, and no cell was too small.
- **At the same step the time relaxed method is far from the answer, and H-DSMC of the same order is near.** At $\zeta=0.5$ the first order is off by 0.288, which is 4.6 times the error of Nanbu's scheme; the second by 0.133, where H-DSMC of the second order is to be off by 0.004; the third by 0.054, where H-DSMC of the third order is to be off by 0.0002. The second order of the time relaxed method is farther off than Nanbu's scheme at the same step, and the third is about where Nanbu's scheme is.
- **Why.** Both leave out the terms above their order, but not the same terms. H-DSMC cuts the series in the step: of a quantity that relaxes at the rate $\lambda$ it is off by $(\lambda\zeta)^{m+1}/(m+1)!$ a step, which is small for the quantities that relax slowly, and the stress and the heat flux of a flow are among them ($\lambda$ = 1/2 and 1/3). The time relaxed method cuts the Wild sum, and what it puts in equilibrium is a share $\tau^{m+1}$ of the gas whatever the quantity: it is off by $c_{m+1}\tau^{m+1}$ to the first term, with $c_{m+1}$ near a half for the fourth moment. For $\lambda=1/3$ at the second order that is $0.49\,\zeta^3$ against $0.006\,\zeta^3$. Of the share of a beam that has not yet collided ($\lambda=1$) the time relaxed method has no error at all, at any order, and H-DSMC has the error of its series (Test 1).
- **What it saves is what it gets wrong.** The time relaxed method makes fewer collisions than the others at every step: 2% fewer at the second order at $\zeta=0.1$, a quarter fewer at 0.5, and three hundred times fewer at $\zeta=5$, with a fifth of the particles replaced in a mean collision time. The collisions that it does not make are those of the terms that it has put in equilibrium, and the error is in proportion: where it costs what the others cost it is near, and where it is cheap it has brought the gas most of the way to equilibrium in one step.
- **Bird's scheme and the exact weights have no error at any step up to five mean collision times**, at half a pair for each particle in a mean collision time, the same as at a short step. The exact weights are the Wild sum with every term kept and made by collisions: in a cell of a million particles they counted less than one in a million collisions.

**Test 17 between two planes: the sheared gas of Test 5**, with 100 000 particles in 200 cells, 500 in a cell, in 8 runs to the time 4000. The table has the viscosity over that of the theory, and in brackets what the method is to give; the errors of the means are 0.001 to 0.003. For the time relaxed method the brackets hold two numbers: what its scheme gives, and that with what the particles replaced keep in a cell of 500 (Tests 16 and 17, as built).

| $\zeta$ | 0.1 | 0.25 | 0.5 | 1 | 2.5 | 5 |
|---|---|---|---|---|---|---|
| Bird's scheme | 1.000 (1.000) | 0.997 (1.001) | 1.003 (1.005) | 1.016 (1.021) | 1.125 (1.127) | 1.474 (1.474) |
| Nanbu's scheme | 0.970 (0.975) | 0.940 (0.938) | 0.872 (0.875) | | | |
| H-DSMC, second order | 0.992 (1.001) | 1.007 (1.004) | 1.012 (1.018) | | | |
| H-DSMC, third order | 0.996 (1.000) | 0.997 (1.001) | | | | |
| Time relaxed, first order | 0.967 (0.935, 0.973) | 0.875 (0.863, 0.877) | 0.794 (0.787, 0.794) | 0.723 (0.719, 0.723) | 0.798 (0.795, 0.798) | 1.276 (1.275, 1.281) |
| Time relaxed, second order | 1.009 (0.995, 1.013) | 0.986 (0.972, 0.990) | 0.932 (0.921, 0.930) | 0.836 (0.835, 0.840) | 0.844 (0.838, 0.842) | 1.280 (1.282, 1.287) |
| Time relaxed, third order | 0.999 (1.000, 1.001) | 1.012 (0.996, 1.014) | 0.981 (0.974, 0.984) | 0.913 (0.908, 0.914) | 0.876 (0.873, 0.877) | 1.286 (1.287, 1.292) |

The runs of Bird's scheme, Nanbu's and H-DSMC at $\zeta$ = 0.1 and 0.5 are those of Test 5, to the last digit. No cell was too small, and of 5.8 thousand million collisions of the third order 4 were of two particles of one family.

- **In a flow the time relaxed method gives a gas that is not viscous enough, at every step up to 2.5 mean collision times.** At $\zeta=0.5$ the three orders are 21%, 7% and 2% short, where Nanbu's scheme is 13% short, the second order of H-DSMC 1.2% over and Bird's scheme 0.3% over. At $\zeta=1$ they are 28%, 16% and 9% short, where Bird's scheme is 1.6% over. From $\zeta=0.25$ on the first order is farther off than Nanbu's scheme. The second order is nearer than Nanbu's scheme and some five times farther off than the second order of H-DSMC, and the third is about as far under at $\zeta=0.5$ as the second order of H-DSMC is over.
- **At a long step the viscosity is that of the step and not that of the gas.** A step that replaces nearly every particle leaves next to nothing of a stress, and the viscosity $(x/2)(1+r)/(1-r)$ is then $x/2$, a quarter of the collision fraction for Maxwell molecules: 1.25 times the true one at $\zeta=5$, whatever the order, and the three orders measure 1.28. On the way up from 0.72 it passes the true viscosity between $\zeta=3.5$ and 3.7, where two errors cancel. At $\zeta=2.5$ the third order is as far under as Bird's scheme is over, 12%, and at $\zeta=5$ Bird's scheme is 47% over and the time relaxed method 28%, with an eighth of the collisions of Bird's scheme at the one step and a hundredth at the other. Neither has the viscosity of the gas there, and no order of H-DSMC takes such a step.
- **What the particles replaced keep is seen, and it was not expected.** The first run of this test held the time relaxed method to what its scheme leaves of a stress, and the first order at $\zeta=0.1$ came out at 0.967 where the scheme gives 0.935, 25 errors off, with the second and third order 5 to 7 errors off at the short steps and every order on the scheme at the long ones. The cause is the momentum that the particles replaced keep together, set out above: one part in $N$ of the stress of a cell of $N$ particles in every step. With it, 14 of the 18 points are within two of their errors and 15 within three. The three that are not are off by 0.3 to 0.6%, the size of the parts in a thousand that Test 5 leaves in every run: the first order at $\zeta=0.1$, where Nanbu's scheme and both orders of H-DSMC read 0.4 to 0.8% under as well; the third at $\zeta=0.5$; and the second at $\zeta=5$, where a gas 1.28 times as viscous is thinned by the shear by 0.35% and not by 0.21%.

- **It goes as one over the particles of a cell, and it is the time relaxed method's alone.** The same sheared gas at $\zeta=0.1$ with 125, 250 and 1000 particles in a cell (errors of the means 0.001 to 0.003, and 0.005 for Bird's scheme at 125):

  | Particles in a cell | 125 | 250 | 500 | 1000 |
  |---|---|---|---|---|
  | Bird's scheme | 1.002 | 1.000 | 1.000 | 0.998 |
  | Time relaxed, first order | 1.089 | 1.013 | 0.967 | 0.950 |
  | What its scheme gives | 0.935 | 0.935 | 0.935 | 0.935 |
  | With what the particles replaced keep | 1.109 | 1.014 | 0.973 | 0.953 |

  The viscosity of the first order goes from 6.5% short of that of the gas, by its scheme, to 9% over it in cells of 125, and Bird's scheme does not move. In a trial at 125 in a cell Nanbu's scheme read 0.968 where it is to give 0.975, and the third order of the time relaxed method, which replaces eight particles in a hundred thousand at that step, 0.997. At 125 in a cell the formula is 1.8% high. It takes every cell to hold the mean number of particles, and there a step is due to replace 1.1 particles of a cell: a cell that holds fewer than the mean at that step has a shorter step of its own, replaces less than one, and keeps less than one part in $N$. With the scatter of the particles of a cell counted the formula gives 1.097, and the 0.8% that are left are about what Nanbu's scheme is under by, there and at 500 in a cell.
- **So at a short step the time relaxed method has an error that Bird's scheme, Nanbu's and H-DSMC do not have**, of the first order in one over the particles of a cell and growing as the step is shortened: $2/(N\zeta)$ of the viscosity. It is the price of keeping the momentum of a cell exactly while replacing particles, and it is paid where the method is nearest to the others in cost. In the cells of Test 17 it hides half of the error of the first order at $\zeta=0.1$, by chance: the scheme is 6.5% short and the run 3.3%.

**What these runs do not show.**

- **The time relaxed method as the paper of 2001 has it**, where that differs from the two texts that it was built from (Section 11, item 11), and the recursive form of 2009, which is another scheme and was not built.
- **A gas other than Maxwell molecules** under the time relaxed method. Test 17 is run with Maxwell molecules alone, in one cell and between two planes.
- **A flow near the limit of a fluid**, with steps of tens of mean collision times in a gas that is all but in equilibrium, which is what the time relaxed method was made for. The longest step here is five mean collision times, in a gap where the viscosity is what is measured, and there the viscosity of every method is set by the step. Whether replacing particles is the better thing to do where the viscosity no longer matters is another question, and it is not H-DSMC's: no order of it takes such a step.
- **The exact weights beyond one mean collision time of variable hard spheres**, and at a long step in the cells of Test 11. Both would take cells of many thousands of particles.

**What step 9 shows.** What was asked was: at the same step and the same cost, which is nearer, and is there a range of steps in which H-DSMC is the one to choose. The first has a plain answer in one cell: at the steps that an order of H-DSMC takes, it is nearer than the time relaxed method of the same order. At $\zeta=0.5$ the fourth moment of the three orders of the time relaxed method is off by 0.288, 0.133 and 0.054, where Nanbu's scheme is off by 0.063 and the second and third order of H-DSMC by less than the 0.002 that the runs can see; at $\zeta=0.1$ it is 0.103 against 0.012 for the first order and 0.010 against 0.003 for the second, and the third orders are both within the errors. In a flow it is the same from a quarter of a mean collision time on: at $\zeta=0.5$ the viscosity of the three orders is 21%, 7% and 2% short, where that of Nanbu's scheme is 13% short and that of the second order of H-DSMC 1.2% over. At $\zeta=0.1$ in a flow the two are alike to a percent. The costs are near where the errors are compared: at those steps the second order of the time relaxed method makes 2% to a quarter fewer collisions and the third a tenth fewer at the most, and the first, which is the farthest off, half as many at $\zeta=0.5$. The time relaxed method goes on where H-DSMC stops, to steps of any length, but what it gives there is a gas brought to equilibrium too soon: not viscous enough by 9 to 28% at one mean collision time, and with the viscosity of the step alone beyond three. At a short step in the cells of a flow it has an error of its own besides, one part in $N$ of the stress that the particles replaced keep. So H-DSMC has what the time relaxed method has not: the order of its error in the step for every quantity, with every collision made and no particle replaced. The second question has the answer of steps 5 to 8. The exact weights, which are the groups of H-DSMC with every term kept, have the viscosity and the torque of Bird's scheme at every step up to two mean collision times of Maxwell molecules and one of variable hard spheres, and its vortices: the ladder from Nanbu's scheme ends at Bird's, and at no step of these runs is an order of H-DSMC nearer than Bird's scheme at the same step and cost. Against the time relaxed method H-DSMC is the one to choose at the steps that it takes; against Bird's scheme it still is not (Section 11, item 14).

### Test 18, as built

**Test 18, a bound on the error of the time step**, checks the note [error-bound.md](error-bound.md), which proves how far a collision step of the order $m$ can be off (below, what step 10 shows). It is one cell of Maxwell molecules, for the orders 1 to 5, each at the steps that it takes. As it stands it takes two seconds; no page asks for it. It has two parts.

**The scheme, without particles**: the lines of the result. Each is computed from the probabilities that the collision step itself reads, so that the table of the solver is what is checked, at steps from the longest of the order down to a sixteenth of it:

- **The whole distribution.** The error of a step is $\sum_j (w_j-a_j)f_j$, with $a_j$ the probabilities of the step, $w_j=e^{-\zeta}(1-e^{-\zeta})^j$ the exact weights and $f_j$ the groups, each of which is a distribution. So one step is off in total variation by $E_m(\zeta)=\sum_{j\le m}|w_j-a_j|+(1-e^{-\zeta})^{m+1}$ at the most. The result gives it beside its bound $B_m\zeta^{m+1}$ and the bound at the time, $B_m(e^T-1)\zeta^m$.
- **A quantity that relaxes at one rate**, 1, 1/2 or 1/3 (the particles that have not collided, the stress, the heat flux): what the group $j$ holds of it is $c_j=c_{j-1}(j-\lambda)/j$, and a step leaves $\sum_j a_jc_j$. The error of that in one step, and of its power at the time.
- **The eighth moment of the speed** of the gas of Test 3, the first moment that is not linear. For Maxwell molecules the moments of the speed obey the equations of Krook and Wu, $dz_n/dt=-z_n+\sum_k z_kz_{n-k}/(n+1)$, and a collision of a particle of one group with one of another gives $\sum_k g_kh_{n-k}/(n+1)$. The step is run on those moments, group by group, and held to the exact solution.

A line is cut where it comes down to the last digits, $10^{-12}$.

**The particles**: the curves. A gas at rest, hotter along one axis than across it (temperatures 2.2, 0.4 and 0.4), is taken to the time 2 in 2, 3, 4, 5, 6, 8, 10, 12, 16, 20 and 24 steps, of which the first five are the longest steps of the orders 1 to 5, and looked at after its first step and at the end. Two things are measured, as a share of what they were at the start: the particles that have not yet collided, which fall as $e^{-t}$, and the stress, which falls as $e^{-t/2}$. Every point has what was left, the exact answer, what the scheme gives, and the difference from the exact answer with its error.

- **The particles that have not collided are the beam of Test 1 with every particle of the gas a particle of the beam.** After one step they are the particles that the step left in its first group, so their share scatters by less than one particle: it says that the step makes the numbers that its probabilities ask for, which the proof for the particles takes for granted, and it says nothing of the collisions. From the second step on it scatters as any count does. The stress is the measure of the collisions.
- **What stands clear.** For every order and quantity the result names the steps at which the error of the particles is off zero by four of its own errors, in a hundred runs or more. Where two steps or more are, it fits the slope of the error against the step, each point weighted with its error, and gives beside it the slope that the scheme has over the same steps: at the longest steps of an order that is a little under $m+1$ or over $m$, not on them.
- **Every step is to divide the time**, and a request with one that does not is refused.

**Maxwell molecules alone, where this plan first had hard spheres too.** The bound of one step holds for hard spheres as the solver takes them, with the bound of the collision rate of the cell. A run that shows it was not made, for three reasons. The collision fraction of hard spheres is counted against that bound, which is a few times the mean rate (in the flows of Test 5 a step of the same collision fraction is 3.7 times shorter than with Maxwell molecules), so the longest step of an order is a small part of a mean collision time, and the errors are some fifty times smaller for the second order and near two hundred for the third. No quantity of hard spheres has an exact answer to hold them to but the beam of Test 2, which is itself good to 0.3%. And the bound moves from step to step, so that the steps do not divide a fixed time.

### What step 10 shows

**The proof** is the note [error-bound.md](error-bound.md). It starts from one fact, which is the article's derivation read the other way round: the gas that a step of the order $m$ leaves is the series of the exact solution in the step, cut after $\zeta^m$. From that:

- **One step, for any gas whose collision rate has a bound**, is off by $B_m\zeta^{m+1}$ at the most, measured over the whole distribution (the total variation, which is 2 for two gases that share nothing). $B_m$ is 3, 13/3, 25/4, 541/60 and 4683/360 for the orders 1 to 5, about $1.44^{m+2}$. The constant is sharp: the most that a step can be off is $B_m\zeta^{m+1}$ to its first term.
- **A fixed time $T$**, in as many steps as it takes, is off by $B_m(e^T-1)\zeta^m$ at the most, in the same measure.
- **For Maxwell molecules** the time enters as $T$ and not as $e^T$, and the distance of the start from equilibrium multiplies the bound, in a weaker measure of distance.
- **A quantity that relaxes at one rate $\lambda$**, such as the stress, is off by $(\lambda\zeta)^{m+1}/(m+1)!$ of what it was in one step, and by $\lambda T(\lambda\zeta)^m/(m+1)!$ at the time $T$. The first is the article's Eq. (34), now as a bound and not as a first term. Every moment of Maxwell molecules has the slopes $m+1$ and $m$ too, for the step is the Taylor method of the order $m$ on the equations of the moments.
- **The particles of one step**, drawn independently, have on average the gas of the scheme and nothing else, in a cell of any size, when the step is made as the solver makes it: partners drawn without regard to their velocities, and no two particles paired that go back to one in common.
- **Not proved**: that many steps of a cell of $N$ particles stay within a constant over $N$ of the scheme. The runs say that they do (below), and for the first order Babovsky and Illner proved it. Not covered: a gas whose collision rate has no bound. The solver sets a bound in every cell at every step, the largest rate among the particles that the cell holds, and the theorem holds for a step as far as that bound does.

So the order of H-DSMC is a theorem and not only what the tests measure. Trazzi, Pareschi and Wennberg say of schemes that cut Wild's sum that they are of the order $m$ in time, without a proof; no proof of it for the collision step of H-DSMC was found in the texts that could be opened.

**The scheme is under its bounds**, from the probabilities that the collision step reads (`results/test-18.json`, the lines). At the longest step of each order:

| Order | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| Longest step | 1 | 2/3 | 1/2 | 2/5 | 1/3 |
| The distribution, one step, off at the most | 1.53 | 0.730 | 0.240 | 0.0605 | 0.0123 |
| Its bound, $B_m\zeta^{m+1}$ | 3 | 1.28 | 0.391 | 0.0923 | 0.0178 |
| The stress, one step | 0.107 | $5.69\times10^{-3}$ | $1.55\times10^{-4}$ | $2.58\times10^{-6}$ | $2.91\times10^{-8}$ |
| Its bound | 0.125 | $6.17\times10^{-3}$ | $1.63\times10^{-4}$ | $2.67\times10^{-6}$ | $2.98\times10^{-8}$ |
| The stress, at the time 2 | 0.118 | $8.84\times10^{-3}$ | $2.93\times10^{-4}$ | $5.80\times10^{-6}$ | $7.58\times10^{-8}$ |
| Its bound | 0.25 | 0.0185 | $6.51\times10^{-4}$ | $1.33\times10^{-5}$ | $1.79\times10^{-7}$ |

- **The slopes are $m+1$ and $m$.** Between an eighth and a sixteenth of the longest step the most that a step is off has the slopes 1.93, 2.94, 3.95, 4.96 and 5.96. The stress has 1.99, 2.99 and 4.00 in one step for the first three orders and 5.00 for the fourth, and 1.02, 2.02, 3.02, 4.02 and 5.03 at the time. At the longest steps the slopes are not there yet: 1.9 and 1.2 for the first order, 2.9 and 2.2 for the second.
- **The bound of a quantity is tight, and that of the distribution at a fixed time is not.** One step of the stress is within 2 to 15% of its bound at every order. The bound of the whole distribution at the time 2 is 19, 12, 5.0, 1.5 and 0.34 at the longest steps, where two gases cannot differ by more than 2: it says something only for the fifth order there, and for the others at shorter steps. It is a bound for every gas and every start, and pays for that with $e^T$.
- **The eighth moment**, which is not linear, has the slope $m+1$ in one step as well (2.01, 2.99, 4.00 and 5.00). At the time 2 the second order is off by $8\times10^{-6}$ at its longest step and by $2\times10^{-5}$ at half of it: its error changes sign near the longest step, and the slope is 1.8 between a sixth and a twelfth of a mean collision time and 1.9 below that. A slope is read off where the first term of the error leads, and a quantity that is not linear does not say where that is.

**The particles are on the scheme** (`results/test-18.json`: 4000 runs of 100 000 particles, the five orders at 45 pairs of an order and a step; and `results/test-18-high-orders.json`, below). Of the 180 numbers measured, none is further than 3.2 of its errors from what the scheme gives, where 180 numbers are due one near 3. The errors are 2 to 6 parts in $10^5$ of the stress, 1.4 in $10^5$ of the particles that have not collided at the time, and 2 to 4 in $10^7$ of them after one step. The slopes of the error against the step, where it stands clear of the scatter by four errors, with the slope of the scheme over the same steps in brackets:

| Order | Not collided, one step | The stress, one step | Not collided, at the time 2 | The stress, at the time 2 |
|---|---|---|---|---|
| 1 | 1.89 (1.89) | 1.903 ± 0.001 (1.902) | 0.924 (0.924) | 1.144 ± 0.001 (1.143) |
| 2 | 2.94 (2.94) | 2.95 ± 0.04 (2.94) | 2.464 ± 0.002 (2.464) | 2.17 ± 0.02 (2.19) |
| 3 | 3.92 (3.92) | 3.2 ± 0.5 (3.96) | 3.33 ± 0.01 (3.32) | 2.9 ± 0.4 (3.17) |
| 4 | 4.94 (4.95) | under the scatter | 4.1 ± 0.6 (4.31) | under the scatter |
| 5 | 5.92 ± 0.12 (5.96) | under the scatter | under the scatter | under the scatter |

The rows of the first and second order are from the first file, and those of the third to the fifth from the second, at steps of a half to a sixth. A slope with no error is fitted through numbers that scatter by less than its last digit.

- **The first and the second order are seen in everything, at nearly every step.** The stress after one step of the second order has the slope 2.95 ± 0.04 over six steps, and at the time 2.17 ± 0.02 where the scheme has 2.19: the slopes of the particles are those of the scheme at those steps, and those are not yet 3 and 2.
- **The third order is seen in the stress, and its slope only roughly.** `results/test-18-high-orders.json` has 1250 runs of 4 million particles for the third, fourth and fifth order, forty times the cell and twelve times the particles, in 42 minutes on eight processors. None of its 60 numbers is further than 2.5 errors from the scheme. After one step at $\zeta=0.5$ the stress is off by $(-1.65\pm0.12)\times10^{-4}$ where the scheme is off by $-1.55\times10^{-4}$, and at the time 2 by $(-3.01\pm0.16)\times10^{-4}$ against $-2.93\times10^{-4}$: 13 and 19 errors off the exact answer and less than one off the scheme. Three steps stand clear, and through three the slope is known to half a unit. A slope good to a tenth would take 25 times the run.
- **The fourth order is seen in the particles that have not collided at the time 2**, at its two longest steps: off by $(7.9\pm0.4)\times10^{-5}$ and $(3.8\pm0.4)\times10^{-5}$, where the scheme is off by $8.1\times10^{-5}$ and $3.7\times10^{-5}$, with the sign of an even order, which leaves too much. In the stress its error is $2.6\times10^{-6}$ after one step, a quarter of the scatter of that run. What the run says there is that the stress is on the exact answer within that scatter, $1.1\times10^{-5}$, where the third order at the same step is off by $6.4\times10^{-5}$.
- **The fifth order is seen in one number only**, the particles that its first step leaves untouched: off by $(-1.814\pm0.017)\times10^{-6}$ at its longest step, where its probabilities give $-1.818\times10^{-6}$, with the slope 5.92 ± 0.12 over three steps. That number has nothing of the collisions in it. It says that a cell of 4 million particles is given the numbers that the table asks for, to a tenth of a particle on the average of the runs. In everything else the fifth order is on the exact answer within the scatter, 1 to 2 parts in $10^5$ of the stress. To see its error in the stress, $3\times10^{-8}$, no run will do; the scheme without particles is what shows it.
- **Many steps of the particles, which the proof does not reach, stay on the scheme.** At the time 2, after 2 to 24 steps, cells of 100 000 particles are on the scheme to 1.4 parts in $10^5$ of the particles that have not collided and 6 in $10^5$ of the stress, and cells of 4 million to 4 in $10^6$ and 1.6 in $10^5$. An error of the order of one over the particles of a cell would be $10^{-5}$ and less there, and is not looked for by these runs: Section 11, item 1, has it measured in cells of 10 to 50.

**What these runs do not show.** Hard spheres (above: Test 18, as built). The slope of the fourth and the fifth order in a quantity that the collisions make. The bound of the whole distribution with particles: a cell of particles is not a distribution, and its distance from one in total variation has no meaning without a way of smoothing it, which was not tried; the distribution is checked through the probabilities alone. And a flow: the bound is of the collision step, and the error of taking flight and collisions in turn is no part of it.

**What step 10 is worth for the use of the method.** Three things, and a limit.

- *The order is a theorem.* What the article shows by its tests can be stated: the collision step of the order $m$ is off by a known constant times $\zeta^{m+1}$, for any gas whose collision rate has a bound, and the fixed time by a constant times $\zeta^m$.
- *The step can be chosen for the accuracy that is wanted.* To have the stress right to a part in a thousand at the time 2, the bound asks a step of 0.004 of the first order and of 0.15 of the second, and lets the third take its longest step, 0.5, where it is off by less than $7\times10^{-4}$.
- *The particles add nothing to the error of a step but their scatter*, in a cell of any size, as long as the step is made as the solver makes it. That is the reason for the families and for what a group is owed (Section 3): they are what the proof needs, and not only what the runs were found to need.
- *The limit.* The bound is of the collision step alone. A flow has the error of taking flight and collisions in turn as well, $x^2/12$ of the viscosity, which every scheme has (Section 10, beyond the article). At $\zeta=0.5$ that is half a percent, where the collision step of the third order puts the viscosity off by 0.08%: the third order is already under it, and the fourth and fifth, however small their bound, buy nothing in a flow. And Bird's scheme has no error of the collision step for the bound to be compared with. So step 10 gives the method a guarantee and not an advantage.


### Test 19, as built

Test 19 is the test of step 11. The note [charged-particles.md](charged-particles.md) has what it measures on paper.

**The gas.** Charged particles of one kind in one cell, with no fields. A scheme of pairs cannot make a plasma as it is, where every particle is deflected by all the others at once. What the schemes of plasma physics make is a gas of their own: a pair is kept together for a time $\varepsilon$ and turned once, by an angle drawn for $s=\Gamma\varepsilon/g^3$, with $g$ the relative speed of the pair and $\Gamma$ the strength of the deflection. As a gas, its pairs all collide at the rate $1/\varepsilon$, whatever their relative speed, and only the angle depends on it. It is one more collision model of the solver, `hdsmc::charged`, and nothing else of the solver is changed.

**The methods.** Each is run on the gas of the time $\varepsilon$ at the longest step that it takes: Nanbu's scheme at a collision fraction of one, where every particle is in one pair, which is the scheme of Takizuka and Abe and of Nanbu; H-DSMC of the second and third orders at collision fractions of 2/3 and 1/2; and Bird's scheme, which has no error of the step in one cell. So at one $\varepsilon$ every method makes one collision for each particle in a time $\varepsilon$: the methods are compared at the same cost. The times $\varepsilon$ are the time of the test over 10, 20, 40 and 80, and over 160 as well in the run that is stored; the request holds them where the other tests hold their collision fractions.

**The angle.** Each method is run with four ways of drawing the angle of a collision: that of Takizuka and Abe, that of Nanbu, the one angle of the cosine $1-s$ of Bobylev and Nanbu, and one angle made for the stress, with the cosine $\sqrt{1-2s}$, which is not from a paper (`charged-particles.md`, Section 5).

**What is measured.** The gas starts at rest with the temperature 1.4 along one axis and 0.8 across it. The unit of time is the one in which a small difference of the temperatures of the plasma falls at the rate one, at the temperature one, which makes $\Gamma=10\sqrt{\pi}$; with the difference of the test the rate at the start is 0.951. What is measured is the share of the difference that is left at the time 1.

**What it is held against.** No formula gives what the plasma leaves at that time: the formula of the textbooks takes the gas to keep two temperatures and no other shape, which it does not. The test holds every method against 0.4111 ± 0.0004, a number made ahead of time. It is from the two schemes that are nearest, Bird's and Nanbu's with the angle made for the stress, in 64 runs of a million particles with pairs kept for the time over 40, 80, 160 and 320. Bird's scheme comes down to the plasma from above: it leaves 0.4138, 0.4125, 0.4121 and 0.4111, each ± 0.0003, and a line through the four ends at 0.4111 if it is drawn against $\varepsilon$ and at 0.4113 against $\varepsilon^{4/3}$, the two orders that the note gives it. Nanbu's scheme stays about the same number: 0.4099, 0.4112, 0.4111 and 0.4107. The error covers both. These runs were made by a program of the moment, with the collision model and the schemes of this workspace, and are not among the results; the same runs are made again by Test 19 itself, with `--methods nanbu,bird --steps 0.025,0.0125,0.00625,0.003125 --particles 1000000 --runs 64`, in about an hour, and the stored run of the test has the two schemes at the same number at its shortest times (below). A request for another time is refused, since the number is known at the time 1 alone.

Two things in the result are exact, and neither needs that number. The lines: how far the gas of the time $\varepsilon$ is under the plasma in the rate at which the difference falls at the start, for each way of drawing the angle, by a sum over the pairs of the gas at the start; the sum is checked against the closed form of Kogan for a gas of two temperatures. And the first step of Nanbu's scheme, whose mean has a formula in a cell of any size, to which the particles are held.

**Not run: electrons and ions.** The plan had the test measure the temperatures of two kinds of particle coming together as well. That is left out. The question of the step is settled by one kind (below), and two kinds add a second harmonic of the angle to what a law of the angle has to be right for, which no one angle is (`charged-particles.md`, Section 7).

### What step 11 shows

**H-DSMC carries over to charged particles, and it is not nearer the plasma for it.** The note [charged-particles.md](charged-particles.md) has the reasons on paper; here is what was measured.

*On paper.* The schemes of plasma physics keep a pair together for a time $\varepsilon$ and turn it once. That makes a gas of its own, whose pairs all collide at the rate $1/\varepsilon$, and every collision step takes it: the collision fraction of a step is the step over $\varepsilon$, Nanbu's scheme at $\zeta=1$ is the scheme of Takizuka and Abe and of Nanbu, and the bound of step 10 holds as it stands. But there are then two errors. The error of the step, between a scheme and that gas, is the one that the order of H-DSMC removes. The error of the gas, between it and the plasma, is of the first order in $\varepsilon$ and is there at every instant: it is what is left of giving a particle one partner for a time, where in the plasma it has all the others at once. Since a step of the order $m$ needs $\varepsilon$ to be $(m+1)/2$ steps or more, the whole is of the first order in the step for every $m$.

*The gas against the plasma.* How far the gas of the time $\varepsilon$ is under the plasma in the rate at which the difference of the temperatures falls at the start, with no particles, for $\varepsilon$ the time of the test over 10 to 160:

| The angle | $1/10$ | $1/20$ | $1/40$ | $1/80$ | $1/160$ | The slope in the end |
|---|---|---|---|---|---|---|
| Takizuka and Abe | 28.4% | 18.9% | 11.9% | 7.2% | 4.2% | 0.95 |
| Nanbu | 21.8% | 13.5% | 8.0% | 4.6% | 2.5% | 0.97 |
| One angle, of the cosine $1-s$ | 11.9% | 6.7% | 3.6% | 1.9% | 1.0% | 0.98 |
| One angle, for the stress | 5.3% | 2.4% | 1.0% | 0.4% | 0.2% | 1.33 |

No collision step on that gas, of any order, takes this away. What changes it is how the angle of a collision is drawn. The first three ways are from the papers. The fourth was made for this: one angle for one $s$, with the cosine $\sqrt{1-2s}$, which leaves of the stress of a pair $1-3s$ and no term in $s^2$; with it the gas is off by its slowest pairs alone, by the order $4/3$.

*The particles.* What is left of the difference at the time 1, in 100 runs of 250 000 particles, where the plasma leaves $0.4111\pm0.0004$. Each number has an error of 0.0005 to 0.0007. Every method makes as many collisions at one $\varepsilon$.

| The angle | The method | $1/10$ | $1/20$ | $1/40$ | $1/80$ | $1/160$ |
|---|---|---|---|---|---|---|
| Takizuka and Abe | Every particle in one pair | 0.5042 | 0.4694 | 0.4471 | 0.4316 | 0.4237 |
| | Bird's scheme | 0.5164 | 0.4766 | 0.4506 | 0.4345 | 0.4239 |
| | H-DSMC, second order | 0.5169 | 0.4765 | 0.4498 | 0.4339 | 0.4239 |
| | H-DSMC, third order | 0.5161 | 0.4760 | 0.4508 | 0.4340 | 0.4244 |
| Nanbu | Every particle in one pair | 0.4732 | 0.4483 | 0.4337 | 0.4236 | 0.4179 |
| | Bird's scheme | 0.4869 | 0.4561 | 0.4368 | 0.4253 | 0.4202 |
| | H-DSMC, second order | 0.4872 | 0.4555 | 0.4368 | 0.4247 | 0.4192 |
| | H-DSMC, third order | 0.4884 | 0.4559 | 0.4357 | 0.4254 | 0.4194 |
| One angle, of the cosine $1-s$ | Every particle in one pair | 0.4346 | 0.4235 | 0.4182 | 0.4146 | 0.4134 |
| | Bird's scheme | 0.4491 | 0.4307 | 0.4220 | 0.4172 | 0.4142 |
| | H-DSMC, second order | 0.4494 | 0.4317 | 0.4227 | 0.4170 | 0.4143 |
| | H-DSMC, third order | 0.4497 | 0.4324 | 0.4226 | 0.4170 | 0.4144 |
| One angle, for the stress | Every particle in one pair | 0.4108 | 0.4094 | 0.4090 | 0.4100 | 0.4106 |
| | Bird's scheme | 0.4275 | 0.4179 | 0.4141 | 0.4121 | 0.4124 |
| | H-DSMC, second order | 0.4280 | 0.4177 | 0.4135 | 0.4113 | 0.4111 |
| | H-DSMC, third order | 0.4269 | 0.4177 | 0.4147 | 0.4119 | 0.4128 |

- **H-DSMC is on the gas of the time $\varepsilon$, as Bird's scheme is.** Of the 40 numbers of the second and third orders, none is further from that of Bird's scheme than 2.2 errors of their difference. Its step has its order, and comes to the gas; what is left is the error of the gas, which it shares with Bird's scheme.
- **The scheme of every particle in one pair is nearer the plasma than both, at every time and with every angle.** With the angle of Takizuka and Abe, Bird's scheme and H-DSMC are off by 1.0 to 1.1 times as much; with Nanbu's angle by 1.1 to 1.3 times; with the one angle of the cosine $1-s$ by 1.3 to 1.7 times. What the one pairing leaves is less than what Bird's scheme leaves by $0.12$ to $0.20$ times $\varepsilon$ with every angle, at the three longest times, where that difference stands clear of the scatter: the error of the first order step, of the size that the note gives it ($0.16\,\varepsilon$, half the square of the rate times what is left), and of the sign opposite to the error of the gas.
- **How the angle is drawn counts for far more.** With every particle in one pair and pairs kept for a tenth of the time, the plasma's 0.411 is missed by 0.093 with the angle of Takizuka and Abe, by 0.062 with Nanbu's, by 0.024 with the one angle of the cosine $1-s$, and by 0.002 at the most, at every time, with the one angle made for the stress. That is forty times nearer than the angle of Takizuka and Abe at the least at this time and about twenty at the shorter ones, and nearly as near as the number that it is held against is known.
- **That last one is two errors that cancel, and not an order.** With the angle for the stress the gas of the time $\varepsilon$ is off by the slow pairs alone: Bird's scheme and H-DSMC miss by 0.016 at a tenth and by 0.4 of what they missed by at each halving, the order $4/3$. The one pairing takes away $0.17\,\varepsilon$ more, which at these times is about as much. On paper the one pairing is of the first order and the other two of the order $4/3$, so at short enough times Bird's scheme and H-DSMC are the nearer with this angle; from the time over 80 on, all three are within three errors of the number that they are held against, and the runs do not say.
- **No order above one is seen** with the angles of the papers. At each halving of $\varepsilon$ the error is 0.54 to 0.64 of what it was with the angles of Takizuka and Abe and of Nanbu, a slope of 0.6 to 0.9, and 0.5 to 0.6 of it with the one angle of the cosine $1-s$, but for the last halving, which the scatter blurs.
- The first step of the scheme of every particle in one pair leaves what its formula says, within 2.1 of its errors at all twenty of its numbers. The runs counted nothing: no pair of kin, no collision not made.

**What these runs do not show.**

- Electrons and ions. One kind of particle was run. Two kinds see the first harmonic of the angle as well, in the momentum and the energy that pass between them, and one angle cannot be right for both.
- Any quantity but the stress. The fourth moment sees the fourth harmonic, which is off by the first order with every way of drawing the angle.
- Whether, with the angle for the stress and pairs kept for less than an eightieth of the time, Bird's scheme and H-DSMC come ahead of the one pairing, as the orders on paper say. It would take a number for the plasma known ten times better than this one.
- That the angle for the stress does as well from another start, or at another time. The cancellation that puts the one pairing on the plasma is between an error that goes as $\varepsilon$ and one that goes as $\varepsilon^{4/3}$: it is of these times, and of this gas.
- A proof. That the gas of the time $\varepsilon$ comes to the plasma at the first order is proved in the papers only to the order one half.

**What step 11 is worth for the use of the method.** It was the one place left where H-DSMC might have been ahead: the schemes in use among charged particles pair every particle once, as Nanbu's scheme does, and H-DSMC is far nearer than Nanbu's scheme in a gas. It is not ahead here, and the reason is worth more than the result. In a gas, Nanbu's scheme is off because of the order in which collisions follow one another, and that is what H-DSMC puts right. In a plasma the same scheme is off because a pair is kept for a time, and its error of the step, which is still there, has the other sign and takes some of that away. Putting the step right leaves the larger error bare. What does help in a plasma is on another axis, the way the angle is drawn, and there the runs found more than was looked for: an angle that leaves the stress of a pair right to the second order is far nearer than those of Takizuka and Abe and of Nanbu, with any of the methods. That is not H-DSMC, and it is shown here for one quantity from one start (Section 11, item 13).

### The experiment of step 12, as built

Step 12 has no test of the runner. It is an experiment on a graphics processor, in a folder of its own, [gpu](gpu), which the crates know nothing of ([gpu/README.md](gpu/README.md) has what each file holds).

**The gas.** Maxwell molecules in cells that do not move: the collision step alone. Every pair collides at one rate, so no pair is turned down, and a collision gives the relative velocity of its pair a new direction, every direction as likely. The gas starts as two streams against each other, one at the temperature 1.5 and one at 0.5, which gives it a stress, lost at half the rate of the collisions, and a heat flux, lost at a third of it. Everything is in double precision.

**The contestants.** Seven, each making $N\zeta/2$ collisions a step.

- *Bird's scheme, one thread to a cell*: the pairs of a cell one after another, the cells at once.
- *Bird's scheme in batches*: the pairs of all the cells are drawn first. Every pair not yet made then writes its number to its two particles, a particle keeps the lowest, and the pairs that both their particles kept are made at once; that is done until none is left. Six ways of going about it are tried on every gas (with the pairs still to make sifted out after each batch or not, with the first batches made without a look at what is left, with the pairs to make gathered before they are made), and the fastest is the one that is timed. It leaves the gas of Bird's scheme one pair after another, to the last bit.
- *Nanbu's scheme*, in one round, in 16 shorter steps and in 160. In 160, at $\zeta=0.5$, it is as near the Boltzmann equation as the third order in one step: it is what the third order is to be held against at equal error.
- *H-DSMC of the second and third orders*, and of the fourth and fifth where the accuracy is measured.

**How the pairs of a round are picked.** With nothing to sort and nothing to lock. The particles of a cell are put in a random order by a function of the place, a Feistel network with keys of the cell and the step, and a step is written ahead of its collisions as runs of places: which places a round takes is settled by the scheme alone, since a particle joins the group of its round whether or not its collision changes it. Particles that have met are kept apart by the layout: those that have met are kept together, and a round pairs the members of one such family with those of another. This is the scheme of the article and of the solver with its draws made otherwise (the collisions of a round in whole families with what is owed carried on, each kind of pair given its share of the round and not drawn, one layout for all the cells of a step, random numbers that are a function of a counter), so the two give the same gas in its statistics and not number for number.

**The checks.** 92, made on every card before its runs, and no run is made if one fails. The random numbers give the known answers of their generator. The order of a cell is one to one, and holds every pair of particles, and every three, in given places as often as any other, in cells of 5 particles to a billion (the first try, of six rounds, did not in cells of 100, and the rounds are now as many as the check asks). The layout of a step pairs no two particles that have met, in 125 cases gone through place by place, and leaves over many steps what Eq. (34) says, to $4\times10^{-6}$ of it in cells of 20 000 and more (a first layout that took particles off the front of a group, and not of each kind as the group holds of it, was off by $4\times10^{-5}$ at the fourth order, and this check is what found it). Every contestant keeps momentum and energy to 15 digits. Bird's scheme in batches gives the bits of Bird's scheme one pair after another in all six ways, in one cell and in many. And on the H100, with a billion particles, one step of each contestant leaves of the stress and of the heat flux what it is to leave, within its scatter of $6\times10^{-5}$: Bird's scheme 0.77878 where the Boltzmann equation leaves 0.77880, the third order 0.77864 where Eq. (34) gives 0.77865.

**The runs.** 195, in five blocks, each turning one dial. *A, size*: one cell, a million to a billion particles, $\zeta$ of 0.1, 0.3 and 0.5. *B, layout*: a hundred million particles in 100, 10 000 and a million cells. *C, cost*: a collision made to cost 1, 100 and 10 000 turns of the relative velocity, one after another as a collision followed along its path is, in a cell of 400 000 particles and in one of 40 million. *D, accuracy*: a billion particles taken to two mean collision times by the orders 1 to 5 at five steps each, by Nanbu's scheme at four shorter ones and by Bird's scheme, 16 times each. *E, a second card*: three gases of A and C on a B200. A run takes two steps that are not timed and then times three sets of twenty, each step on its own with the card waited for. From a hundred million particles on the three sets agree to 0.14% in the middle of the runs and to 3% at the worst; with a million particles they differ by 6% in the middle and by up to a third, and the times of the small gases are to be read so. The card is an H100 of 80 GB for A to D. All of it takes 25 minutes of an H100 and one of a B200. The results are in [results/gpu](results/gpu), with the tables as [results/gpu/tables.txt](results/gpu/tables.txt).

**What was fixed ahead of the runs.** That H-DSMC ahead of the best of Bird's two by 2 times or more at equal error is a win, by 1.2 to 2 a modest one, and by less none.

### What step 12 shows

**On a graphics processor the collision step of H-DSMC is two to three times as fast as Bird's scheme, at an error of the step that is under the scatter of a billion particles. Nanbu's scheme is as fast, and far less accurate; what the higher orders add is the accuracy at that speed, and they add it without a cost only where a step has too few collisions to fill the card.**

*A, one cell and a cheap collision.* Milliseconds for one step on the H100.

| Particles | $\zeta$ | Bird, a thread to the cell | Bird in batches | Nanbu | Nanbu in 160 | Second order | Third order | Third order against Bird in batches |
|---|---|---|---|---|---|---|---|---|
| $10^6$ | 0.1 | 43.7 | 0.202 | 0.031 | 2.51 | 0.041 | 0.056 | 3.6 |
| | 0.3 | 131 | 0.189 | 0.043 | 2.50 | 0.048 | 0.055 | 3.4 |
| | 0.5 | 218 | 0.187 | 0.054 | 2.61 | 0.059 | 0.064 | 2.9 |
| $10^7$ | 0.1 | 546 | 0.386 | 0.158 | 2.62 | 0.154 | 0.164 | 2.4 |
| | 0.3 | 1640 | 0.946 | 0.383 | 2.63 | 0.400 | 0.404 | 2.3 |
| | 0.5 | 2730 | 1.56 | 0.618 | 2.50 | 0.636 | 0.641 | 2.4 |
| $10^8$ | 0.1 | 5530 | 4.00 | 1.41 | 3.16 | 1.43 | 1.44 | 2.8 |
| | 0.3 | 16 600 | 11.7 | 4.10 | 5.29 | 4.12 | 4.15 | 2.8 |
| | 0.5 | 27 500 | 20.1 | 6.78 | 9.33 | 6.77 | 6.85 | 2.9 |
| $10^9$ | 0.1 | 55 200 | 39.8 | 14.0 | 17.5 | 14.0 | 14.1 | 2.8 |
| | 0.3 | 167 000 | 122 | 41.9 | 46.7 | 41.7 | 41.8 | 2.9 |
| | 0.5 | 278 000 | 206 | 69.8 | 75.2 | 69.1 | 69.2 | 3.0 |

The six longest times of the first column are of a part of a step, timed and scaled to the whole, since one thread makes those pairs in turn and the time goes as the pairs.

- **From a hundred million particles on, H-DSMC is 2.8 to 3.0 times as fast as Bird's scheme in batches**, at every step: a billion particles at $\zeta=0.5$, 250 million collisions, in 69 ms against 206. With ten million it is 2.3 to 2.4 times. With a million every contestant is in the cost of starting its kernels, and the 3 to 4 times there is of that cost and not of the collisions: with the layout of a step, which the host makes ahead and which does not grow with the gas, counted in, it is 1.3 to 1.5.
- **The orders cost nothing.** A step of the third order takes what a step of Nanbu's scheme takes, to a part or two in a hundred from a hundred million particles on and to a twentieth with ten million: the time is that of the collisions, and all the round schemes make as many.
- **Why Bird's scheme is slower.** Its 250 million pairs fall into 8 batches, and that is not what costs: to find which pairs a batch can make, each pair writes to and reads from a table of the particles besides the velocities, which on a card is as dear as the collision. A third of its step is the claims, and two thirds the pass that makes the pairs and reads the claims again. H-DSMC touches the velocities and nothing else.
- **One thread to the one cell is no contestant**: more than a thousand times slower than the batches.

*D, the error, with a billion particles.* The error of the stress at two mean collision times, against what the Boltzmann equation leaves of it, as the mean of 16 runs with the scatter of that mean, and the seconds on the H100 to reach that time.

| | Steps | $\zeta$ | Error found | $\pm$ | Eq. (34) | Seconds |
|---|---|---|---|---|---|---|
| Bird in batches | 4 | 0.5 | $+3\times10^{-5}$ | $4\times10^{-5}$ | 0 | 0.824 |
| Nanbu | 4 | 0.5 | $-1.40\times10^{-1}$ | $6\times10^{-5}$ | $-1.40\times10^{-1}$ | 0.280 |
| | 64 | 0.031 | $-7.83\times10^{-3}$ | $6\times10^{-5}$ | $-7.86\times10^{-3}$ | 0.284 |
| | 1024 | 0.002 | $-4.3\times10^{-4}$ | $4\times10^{-5}$ | $-4.9\times10^{-4}$ | 0.340 |
| | 4096 | 0.0005 | $-1.3\times10^{-4}$ | $5\times10^{-5}$ | $-1.2\times10^{-4}$ | 0.469 |
| Second order | 3 | 0.667 | $+2.40\times10^{-2}$ | $6\times10^{-5}$ | $+2.40\times10^{-2}$ | 0.276 |
| | 6 | 0.333 | $+5.32\times10^{-3}$ | $6\times10^{-5}$ | $+5.26\times10^{-3}$ | 0.278 |
| | 12 | 0.167 | $+1.23\times10^{-3}$ | $6\times10^{-5}$ | $+1.23\times10^{-3}$ | 0.279 |
| | 24 | 0.083 | $+3.3\times10^{-4}$ | $4\times10^{-5}$ | $+3.0\times10^{-4}$ | 0.281 |
| | 48 | 0.042 | $+7\times10^{-5}$ | $4\times10^{-5}$ | $+7\times10^{-5}$ | 0.284 |
| Third order | 4 | 0.5 | $-7.5\times10^{-4}$ | $4\times10^{-5}$ | $-8.0\times10^{-4}$ | 0.277 |
| | 8 | 0.25 | $-1.1\times10^{-4}$ | $5\times10^{-5}$ | $-9\times10^{-5}$ | 0.279 |
| | 16 | 0.125 | $-5\times10^{-5}$ | $5\times10^{-5}$ | $-1\times10^{-5}$ | 0.281 |
| Fourth order | 5 | 0.4 | $+4\times10^{-5}$ | $4\times10^{-5}$ | $+2\times10^{-5}$ | 0.278 |
| | 10 | 0.2 | $+1.0\times10^{-4}$ | $5\times10^{-5}$ | $+1\times10^{-6}$ | 0.280 |
| Fifth order | 6 | 0.333 | $+3\times10^{-5}$ | $5\times10^{-5}$ | $-2\times10^{-7}$ | 0.278 |

The other fourteen rows are in the file; none is further from Eq. (34) than 2.1 of its scatters.

- **The errors are those of Eq. (34)**, as far as a billion particles show them: the first order at steps from 1 down to a two thousandth, the second at all five steps, the third at its two longest. The fourth and fifth are under the scatter at every step, as they are to be.
- **At the time, every round scheme has taken 0.28 seconds and Bird's scheme 0.82**, whatever the step and the order, down to steps of 0.03: 2.9 to 3.0 times.
- **So at equal error it is a win, by the measure fixed ahead.** The third order at $\zeta=0.25$, the fourth at any step and the fifth are within the scatter of the gas itself, which for one run of a billion particles is $2\times10^{-4}$, and they are there in a third of the time of Bird's scheme.
- **And Nanbu's scheme can have nearly as much, if it is cut fine enough.** To be within $1.3\times10^{-4}$ it takes 4096 steps where the third order takes 8, and its time is then 0.47 seconds against 0.28: in a cell this large a round of very few pairs still costs little. In 160 parts of a step (the sixth column of the table of A) it is as near as the third order at $\zeta=0.5$ and 9% slower with a billion particles, 36% with a hundred million, 3.9 times with ten million and 41 times with a million. The fewer the collisions of a step, the more a round costs beside them, and the more the orders are worth.

*C, the cost of a collision.* Milliseconds for one step on the H100 at $\zeta=0.5$. A cell of 400 000 particles makes 100 000 collisions a step, and one of 40 million makes ten million.

| Particles | Turns of a collision | Bird in batches | Nanbu | Nanbu in 16 | Nanbu in 160 | Second order | Third order | Third order against Bird |
|---|---|---|---|---|---|---|---|---|
| 400 000 | 1 | 0.311 | 0.045 | 0.356 | 3.53 | 0.058 | 0.112 | 2.8 |
| | 100 | 0.331 | 0.070 | 0.385 | 3.89 | 0.066 | 0.084 | 4.0 |
| | 10 000 | 3.70 | 0.896 | 4.75 | 47.1 | 1.20 | 1.21 | 3.1 |
| 40 million | 1 | 7.71 | 2.55 | 2.88 | 4.00 | 2.56 | 2.60 | 3.0 |
| | 100 | 8.91 | 2.99 | 3.31 | 3.65 | 3.01 | 3.02 | 3.0 |
| | 10 000 | 94.3 | 84.6 | 87.0 | 93.9 | 84.6 | 84.8 | 1.1 |

- **With a costly collision and a step of a hundred thousand of them, the time of a step is its rounds.** The card has room for all the pairs of a round at once, so a round takes about as long as one collision, 0.3 ms, however many pairs it has: one round of Nanbu's scheme 0.9 ms, the three of the third order 1.2, the 8 batches of Bird's scheme 3.7, 16 rounds 4.8, and 160 rounds 47. The third order is 3.1 times as fast as Bird's scheme, and **39 times as fast as the Nanbu's scheme that is as accurate**. This is the gas of step 12 in which the orders are worth most, and the one that the search of what the method is for had pointed at: collisions followed along their paths, of which a step holds some hundred thousand.
- **With a costly collision and ten million of them a step, nothing is ahead.** The card is full, the time is that of the collisions, and every contestant makes as many: all but Bird's scheme with one thread are within 11%.
- A collision of 100 turns is still cheap: the rows are those of the cheap collision. In the cell of 400 000 they are times of a twentieth of a millisecond, in which the three sets of a run differ by up to a half, and the 2.8 and the 4.0 are not to be told apart.

*B, many cells.* A hundred million particles at $\zeta=0.3$; milliseconds for one step on the H100.

| Cells | Bird, a thread to a cell | Bird in batches | Nanbu | Second order | Third order | Third order against the faster Bird |
|---|---|---|---|---|---|---|
| 100, of a million particles | 206 | 5.70 | 2.40 | 2.78 | 2.82 | 2.0 |
| 10 000, of 10 000 | 3.59 | 5.07 | 2.33 | 2.42 | 2.53 | 1.4 |
| A million, of 100 | 5.21 | 4.37 | 2.07 | 2.18 | 2.37 | 1.8 |

- **In many cells the third order is 1.4 to 2.0 times as fast as the faster way of running Bird's scheme**: a modest win, by the measure fixed ahead. Bird's scheme with a thread to a cell is at its best with cells of ten thousand, where a cell is small enough to make its pairs in turn and there are enough cells to fill the card, and it is the nearest there.
- **In cells of 100 the error is that of the cell and not of the step, and H-DSMC has more of it.** At the time 2.1 the stress of the whole gas is off the Boltzmann equation by $+0.33\%$ with Bird's scheme, $+0.90\%$ with the third order and $+1.25\%$ with the second, of which $0.44\%$ is its step; Nanbu's scheme in 160 has Bird's $+0.32\%$. The reason is one for all: the momentum of a cell is kept, so the hundredth of the stress that is in the mean velocities of the cells is not lost at all, and the rest is lost a little faster. Nanbu's scheme in one round has a formula for it there, $0.3234$, and leaves $0.3233$. A fifth of the $0.90\%$ is of this build alone: the one layout that all the cells share makes whole collisions in a cell of 100, and the third round has less than one. So the 1.8 times of that row is at an equal step and not at an equal error. In cells of 10 000 and of a million all the errors but those of the step are within the scatter of a hundred million particles, $6\times10^{-4}$.

*E, the second card.* On a B200, which is the newer, at $\zeta=0.5$: a billion particles in 50.1 ms for the third order against 118 for Bird's scheme in batches, 2.4 times; a hundred million in 4.72 against 10.7, 2.3 times; and the costly collision in the cell of 400 000 in 1.22 against 3.11, 2.6 times, with Nanbu's scheme in 160 at 47.8. The newer card is 1.7 to 1.9 times as fast as the H100 at Bird's scheme and 1.4 times at H-DSMC, so the lead is smaller on it, and it is the same finding.

**What these runs do not show.**

- A flow. The gas does not move. In the flow codes on graphics processors that the search of what the method is for found, the collisions of a cheap gas are 9 to 27% of the time of a step, in cells of 2 to 50 particles, so the 1.4 to 2.0 times of the many cells of these runs is 1.03 to 1.16 times in the whole, and in cells that small the error of the cell is to be measured first. Where the collisions are nearly all of the time, they are costly, and the lead is then 3 times with a hundred thousand of them a step and none with ten million.
- Another gas. Maxwell molecules turn no pair down. With hard spheres the pairs of a round that are turned down are still drawn, in every scheme, and the times change for all.
- The best that Bird's scheme can do. The batches here are found by claims, in the fastest of six ways, and they give Bird's gas to the bit; that is the whole of the case that the comparison is fair. A way to find them that reads less would close some of the gap, and none is known to the author of these runs.
- Single precision, more cards than one, and a processor with many cores, which Test 15 has on a laptop alone.
- An error of the fourth or fifth order. A billion particles and 16 runs see no error under $4\times10^{-5}$.
- A host as fast as its card. The layout of a step is made in Python, a tenth of a millisecond for the third order and 5 for Nanbu's scheme in 160, ahead of the steps and outside their times. It does not grow with the gas, and the tables in the file give every ratio with it counted in as well: from a hundred million particles on it changes none by more than a tenth, but for Nanbu's scheme in 160.

**What was expected, and what came.** Before the runs the plan of the experiment had the lead in one large cell at 1.5 to 2.5 times, about that of Nanbu's scheme in shorter steps; it is 2.8 to 3.0, and Nanbu's scheme does share it. It had no lead in many small cells; there is one in speed, of 1.4 to 2.0, and in cells of 100 it is paid for in the error of the cell. And it had the clearest lead with a costly collision and some hundred thousand of them a step, for the reason that the runs bear out: the time is then the rounds.

**What step 12 is worth for the use of the method.** It is the first step of the five in which H-DSMC is ahead of Bird's scheme, and by the measure that was fixed before it was run. Three things have to be said with it. It is ahead in speed and not in accuracy: its error is under the scatter and Bird's scheme has none. Most of the speed belongs to any scheme that makes its pairs in rounds, Nanbu's too: what is H-DSMC's own is that it has the accuracy in three or four rounds, which is worth nothing in a cell of a billion particles and a factor of 39 where a round is dear. And it is the collision step: a flow with a cheap collision gains a tenth at the most.

### The experiment of step 13, as built

Step 13 is the second experiment of the folder [gpu](gpu): a whole flow on a graphics processor, where step 12 had the collision step alone in a gas that does not move ([gpu/README.md](gpu/README.md), second half, has what each file holds).

**The flows.** Three of the solver's, between two planes, in its units and with its numbers: the sheared gas and the shear wave of Test 5, and the wall set in motion of Test 10. Maxwell molecules, double precision, flight and collisions in turn. The gas is so many copies of the flow side by side, so that two hundred cells of five million particles and twenty million cells of fifty are the same billion particles in the same flow.

**A step.** Flight with the ends of the gap (a wall that sends a particle back at its own temperature and speed, a mirror, an open end); the particles put side by side cell by cell, by counting, into a second copy of the gas; a plan for each cell, which turns Eq. (29) into whole numbers of pairs for the particles that the cell holds at that step, with the collision fraction of the cell as the solver has it, and carries what the cell is owed; and the collisions. For H-DSMC the places that a round pairs are a closed form of the plan, for the orders 1 to 3, in a random order of the cell that sorts nothing. The pairs of a round are made in one of three ways that leave the same gas to the last bit, and the fastest on each gas is timed: one thread to a pair with as many threads to a cell as the fullest needs, the same with no thread left idle, or one thread to a cell. Bird's scheme has its two ways of step 12, and its batches their six.

**The contestants.** Six: Bird's scheme with a thread to a cell and in batches, Nanbu's scheme in one round and in 16 shorter steps, and H-DSMC of the second and third orders. A contestant is run at a step only if the longest step of its cells is 1.2 times that step or more, the solver's rule, so the third order is run at 0.4 where the others are run at 0.5.

**The checks.** 135 on every card before its runs: the 92 of step 12 and 43 of the flow. The places of the pairs of 208 cells, of 2 particles to 3000, gone through place by place: none twice in a round, each pair from the groups it is to take, no two particles that have met. The collisions of a cell over its steps are what Eq. (29) asks. After flight every particle lies in the stretch of its cell and none is lost. A gas with no ends keeps its momentum and energy and stays even; between two walls at its temperature it stays at that temperature; over one sliding wall, with no collisions, it has the velocity of the particles that have met the wall by then. Every contestant keeps momentum and energy to 15 digits. Bird's scheme in batches leaves the gas of a thread to a cell bit for bit in all six ways, and the three ways of the rounds leave one gas. A gas of two temperatures loses of its stress what Eq. (34) says, for every contestant. And the shear wave gives each of four contestants the viscosity that its step is to give, within its scatter.

**The runs.** 364, in seven blocks and one check. *F1, cells*: the sheared gas of a billion particles, and of a hundred million, at $\zeta=0.3$, in cells of 50 particles to 5 million. *F2, step*: a billion at $\zeta=0.1$ and at the longest step (0.5, and 0.4 for the third order). *F3*: ten million particles. *F4, a flow that changes*: the wall set in motion, a billion particles and a hundred million taken to the time 100 at three steps. *F5, accuracy*: the shear wave of a hundred million particles at the steps 0.1 to 0.4, eight times each. *F6, cost*: a collision of 10 000 turns, with a hundred thousand collisions a step and with ten million. *F7, a second card*: one and two billion particles on a B200. *V*: the sheared gas settled and measured, as Test 5 has it. A timing run finds the fastest way of its contestant, takes ten steps that are not timed and then times three sets of twenty, each step on its own with the card waited for after its flight and after its collisions. The three sets agree to 0.07% in the middle of the runs and to 2.5% at the worst.

**What was fixed ahead of the runs.** The measure is a whole step, at Bird's accuracy, against the faster of Bird's two ways: 1.5 times or more is a win, 1.15 to 1.5 a modest one, less is none. The guess written down with it: 1.2 to 1.8 in cells of 50 000 particles and more, 1.05 to 1.2 in cells of 50 to 500, and the largest lead with the costly collision.

**What was changed after a first run, and why.** The matrix was run once, and its block F6 had H-DSMC behind Bird's scheme with ten million costly collisions a step, 0.73 times as fast. The cause was in how the rounds were run and not in the scheme: the cells of a flow do not all make the same number of pairs, the rounds gave every cell as many threads as the fullest, and a thread with no pair stands idle beside those that collide, which Bird's batches had been spared since step 12 by gathering their pairs. The rounds were given the same (the third way above), the checks were made again, and the whole matrix was run again. Both runs of F6 are kept (`flow-first-` and `flow-final-` in [results/gpu](results/gpu)); every number below is of the second run. Bird's times changed by 0.3% in the middle between the two runs.

### What step 13 shows

**In a whole flow on a graphics processor, H-DSMC of the third order is 1.3 to 1.5 times as fast as Bird's scheme in cells of 500 particles and more, at the same accuracy as Bird's scheme: a modest lead by the measure fixed before the runs, and not a win. It has no lead in cells of 50 particles. Its collisions alone are twice as fast, as in step 12; flight and the putting of the particles side by side are shared by all and are half of a step.**

*F1, the size of a cell.* A billion particles at $\zeta=0.3$ on the H100, milliseconds for a whole step, and how many times the third order is ahead of the faster Bird.

| Particles in a cell | Bird, a thread to a cell | Bird in batches | Nanbu | Nanbu in 16 | Second order | Third order | Ahead, whole step | Ahead, collisions alone |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 84.1 | 114.9 | 80.3 | 102.1 | 81.1 | 82.4 | 1.02 | 1.06 |
| 500 | 102.2 | 97.9 | 72.8 | 84.0 | 74.4 | 75.3 | 1.30 | 1.96 |
| 5 000 | 103.2 | 100.3 | 76.0 | 85.3 | 76.4 | 77.3 | 1.30 | 1.91 |
| 50 000 | 85.9 | 102.5 | 74.5 | 84.9 | 77.7 | 77.9 | 1.10 | 1.32 |
| 500 000 | 347.8 | 106.8 | 77.6 | 93.9 | 81.2 | 81.2 | 1.32 | 1.98 |
| 5 million | 1456 | 127.0 | 84.9 | 91.5 | 86.1 | 86.3 | 1.47 | 2.27 |

With a hundred million particles the row is the same to a few parts in a hundred (1.03, 1.29, 1.11, 1.32, 1.33). The collisions are 48% of Bird's step in batches and 32% of H-DSMC's; the rest is flight and the putting side by side, about 50 ms for a billion particles, the same for every contestant. Two rows stand out. In cells of 50 a thread to a cell is the best way for Bird's scheme, and H-DSMC is level with it: there the pairs of a cell are few, and a thread has them made as soon as it has found them. And where the cells are 20 000 of 50 000 particles, a thread to a cell does well for Bird's scheme again, and the lead falls to 1.10.

*F2, the step.* A billion particles. At $\zeta=0.1$ the collisions are a fifth of a step and the lead is 1.13 in cells of 500 and 1.21 in cells of 500 000. At the longest step Bird's scheme takes 0.5 and the third order 0.4, so the two are held over an equal time of the flow, not a step: 1.21 and 1.28. The second order takes 0.5 and is 1.40 and 1.49 ahead, with an error of the step about three times Bird's.

*F5, accuracy against time.* The shear wave of a hundred million particles, eight runs each: how far the viscosity is from the theory's, and the seconds of card to the end of the wave.

| Step | Bird in batches | Nanbu | Nanbu in 16 | Second order | Third order |
|---:|---:|---:|---:|---:|---:|
| 0.1 | +0.12%, 11.5 s | $-2.38$%, 9.1 s | $-0.07$%, 10.8 s | +0.12%, 9.3 s | +0.11%, 9.3 s |
| 0.2 | +0.17%, 6.7 s | $-4.81$%, 5.0 s | $-0.16$%, 6.5 s | +0.33%, 5.3 s | +0.14%, 5.3 s |
| 0.3 | +0.28%, 5.3 s | $-7.22$%, 3.8 s | $-0.19$%, 5.0 s | +0.62%, 4.0 s | +0.25%, 4.0 s |
| 0.4 | +0.41%, 4.8 s | $-9.65$%, 3.2 s | $-0.22$%, 4.3 s | +1.16%, 3.3 s | +0.39%, 3.4 s |

Each number has an error of 0.02 to 0.04%. The third order and Bird's scheme are the same at every step, to their scatter: what they are both off by is what taking flight and collisions in turn costs, which Bird's scheme pays as the third order does, so in a flow the third order is as accurate as Bird's scheme and not more. Every contestant is a little above what its step is to give, by 0.08% in the middle and 0.02 to 0.19% in all, Bird's scheme with the rest, so it is not of the collision step; cells of a width are known to add to the viscosity, and whether that is all of it was not run down. At an equal step, which is here an equal accuracy, the third order reaches the end of the wave 1.23, 1.27, 1.33 and 1.40 times sooner than Bird's scheme. The second order is as fast and two to three times further off from the step 0.2 on. Nanbu's scheme is the fastest and is off by a fortieth to a tenth. In 16 shorter steps it is as near the theory as Bird's scheme or the third order, a little ahead of Bird's scheme in time (1.03 to 1.12) and behind the third order by 16 to 25%.

*F4, the wall set in motion.* A billion particles to the time 100. At $\zeta=0.3$ in cells of 500 the gas has taken 0.9685, 0.9833 and 0.9916 of the momentum of the closed form at the times 25, 50 and 100 by the third order, 0.9680, 0.9830 and 0.9914 by Bird's scheme, and the solver's Test 10 has 0.9681, 0.9835 and 0.9911 for Bird's scheme: the flow on the card is the solver's flow. Nanbu's scheme has 0.9427, 0.9540 and 0.9597. The third order is at the time 100 in 25.0 s against 32.4 for the faster Bird (1.30), and in one copy of the flow, with cells of 2.9 million particles, in 27.6 s against 40.1 (1.45). At $\zeta=0.1$ the leads are 1.13 and 1.24, and with the third order at 0.4 against Bird's scheme at 0.5, 1.20 and 1.35.

*F6, a costly collision.* A collision of 10 000 turns, in cells of 500. With 105 000 collisions a step the third order takes 1.72 ms against 3.02 for Bird's scheme in batches (1.75 times), the second order 1.39 and Nanbu's scheme 1.33; Nanbu's scheme in 16 takes 5.55. With ten million collisions a step all are level, 94.7 ms against 97.9 (1.03): the card is full either way. Before the rounds were packed these were 1.54 and 0.73.

*F7, the B200.* A billion particles in one copy of the flow: 42.8 ms a step against 57.0 (1.33). In cells of 500 Bird's scheme with a thread to a cell is the fastest there, 44.1 ms against 46.3 for the third order (0.95), and the same with two billion particles, 88.0 against 92.7 (0.95). In cells of 500 the card is 1.6 times as fast as the H100 at the third order's step and 2.3 times at Bird's with a thread to a cell.

*V, the sheared gas.* Settled for 600 mean collision times and measured for 400, with a hundred million particles, the viscosity is 0.47% under what the step is to give for Bird's scheme, 0.45% for the third order, 0.42% for the second and 0.31% for Nanbu's scheme (the solver's Test 5 has Bird's scheme 0.26% under, with an error of 0.24%). It is common to the four and it shrinks with the shear: with the walls at half their speed Bird's scheme is 0.23% under and the third order 0.17%. So most of it is of the flow, whose shear is not small beside its collisions, and none of it sets the contestants apart. What is left of it at a small shear was not run down.

**What was expected, and what came.** The guess had 1.2 to 1.8 in cells of 50 000 particles and more: it is 1.10 to 1.47. It had 1.05 to 1.2 in cells of 50 to 500: it is 1.02 in cells of 50 and 1.30 in cells of 500. It had the largest lead with the costly collision: that is so with a hundred thousand collisions a step (1.75) and not with ten million (1.03). Step 12 had reckoned from the share of the collisions in a step on a processor, 9 to 27%, that a flow would gain 1.03 to 1.16; on the card the collisions are a third to a half of a step, and the gain is larger than that.

**What it does not show.**

- A flow in two or three dimensions, a mixture, or a gas with a collision that turns pairs down. The flows are between two planes, of Maxwell molecules.
- That nothing faster can be written for either side. In cells of 50 and on the B200 in cells of 500, a thread to a cell is the best way for both, and there H-DSMC pays for the random order of its cell place by place where Bird's scheme draws a pair at once. A shuffle of the cell by its one thread may be cheaper; it was not tried.
- A lead in accuracy. In a flow with flight and collisions in turn the third order has the error of Bird's scheme, and the fourth and fifth orders, which the flow kernels do not have, would have it too.
- The same run number for number on the card. The particles of a cell end in no set order when they are put side by side there, so a run is known by its seed in its statistics.

**What step 13 is worth for the use of the method.** It turns the lead of step 12 into what a user of a flow would see. The collision step is still twice as fast, and a whole step is 1.3 to 1.5 times as fast where the cells hold 500 particles and more, at Bird's accuracy, on a card of 80 GB with a billion particles; by the measure fixed ahead that is a modest lead and not a win. It is a lead in speed against Bird's scheme and in accuracy against Nanbu's, which is as fast: the third order is the scheme that has both. And it is gone in cells of 50 particles, which is where a flow in three dimensions on one card is likely to be run.

### The experiment of step 14, as built

Step 14 is the third part of the folder [gpu](gpu): the gases and the flows of the solver's tests that step 13 left out, on the same cards ([gpu/README.md](gpu/README.md), third part, has what each file holds). Step 13 said what it did not show: a mixture, a gas whose pairs can be turned down, a flow that is not between two planes. Step 14 runs them.

**The gases.** Maxwell molecules, hard spheres and variable hard spheres, in the solver's units and with its bound (the rate of a pair at 8 thermal speeds of the hottest gas of the flow, one bound for all its cells and steps). A pair that is turned down keeps its velocities and, in H-DSMC, joins its group all the same. And variable soft spheres, which the solver and the article do not have: a pair turns by an angle from where it points, $\cos\chi=2u^{1/\alpha}-1$, and its viscosity is that of the variable hard sphere times $(\alpha+1)(\alpha+2)/6\alpha$, exact for soft Maxwell molecules and the first approximation for the others. The mixture is argon and helium as Maxwell molecules, with the solver's masses and rates; its pairs are counted for the largest of the three rates in every scheme and collide with their own rate over that, where the solver's H-DSMC levels the rates (Section 3).

**The flows.** The sheared gas and the shear wave in each gas (Test 5); the gas between a hot wall and a cold one (Test 6); the beam through a slab (Test 8); argon adrift in helium, with no flight (Test 7); argon and helium left to mix (Test 13); the gas between a turning cylinder and one at rest (Test 9); the same between two mirrors with cells along the axis, for the vortices (Test 11); and argon and helium in a cylinder whose wall turns (Test 12). Each with the numbers of its test. Flight between two cylinders is the solver's: a straight line in the plane across the axis, the particle brought back to its radius with its velocity turned. The plan of a cell has the volume of its ring, and the cells of the vortices count their particles by a mean over 200 steps, as in the solver. The flows that the solver takes with half a flight on each side of the collisions are taken so.

**The checks.** 197 on every card before its runs, and 206 with the long ones: the 135 of step 13, 53 of the gases and 9 of the cylinders, and of the long ones the heat conduction, the mixing, the torque and the spin-up at the solver's own numbers. A pair is turned down as often as its rate says, in each gas. Every contestant keeps momentum and energy in hard spheres, in soft spheres and in the mixture. Bird's six ways with batches and the three ways of the rounds leave one gas bit for bit in each. Soft Maxwell molecules lose of their stress what their exact viscosity says. A particle that meets no cylinder flies in a straight line; between two mirrors the gas keeps its angular momentum to 15 digits. A cylinder filled to its axis, whose rings go from a hundredth of the mean volume to twice it, makes the collisions of the number density one. Between two cylinders that turn as one body the gas turns with them and is as dense as the law of such a gas says. A ring of vortices that the gas is given is found with its strength.

**The runs.** 206 in the matrix, in eight blocks: *G* the gases, *H* heat, *B* the beam, *D* the drift, *M* mixing, *T* the torque, *R* the vortices, *S* the mixture spun up. Each block has timings of a whole step with a billion particles, made as those of step 13 are, and runs taken to their end for what the solver's test measures: with a billion particles for the heated gas, the beam, the drift, the torque at its fastest speed and the mixture spun up, and with a hundred million for the shear waves (two or four times each), the mixing, the heated hard spheres and the torque at the four speeds. The cards are H100s, and a B200 for the vortices, whose gas of a billion particles with a height for each does not fit in 80 GB. The three sets of a timing agree to 0.07% in the middle of the runs and to 2.4% at the worst. The vortices are timed with a billion particles and taken to their end, the time 20 000, with 12 million: twenty copies of the solver's gas of 600 000 particles, at four speeds, for four contestants, eleven minutes of an H100 each, of which seven are the 20 000 looks at the gas. With a billion particles one such run would be two and a half hours of a B200, and was not made. All of it took six and a half hours of H100 cards and four minutes of a B200.

**What was fixed ahead of the runs.** The measure of step 13 was kept: a whole step against the faster of Bird's two ways, 1.5 times or more a win, 1.15 to 1.5 a modest lead. No guess was written down.

**What was changed after a first run, and why.** The matrix was run once, and the third order came out off by a quarter of a hundredth wherever the gas was not evenly scattered Maxwell molecules: the viscosity of hard spheres 1.0055 where Bird's scheme had 1.0030 (errors of 0.0002 to 0.0004), the same in the variable spheres, the torque 0.3% over Bird's, the drift of argon dying 0.4% too slowly. The second order and Nanbu's scheme were not off, and neither was the third order in Maxwell molecules in step 13. The cause was in the places of the third round, which are of these kernels and not of the scheme. A pair of the second round leaves two particles in the group 2: one that had collided before that pair and one that had not. Where a collision forgets which of its two particles is which, the two have one law, and that is so for Maxwell molecules scattered evenly and equal in mass. Where a pair can be turned down they do not: the one is then a particle of the first round and the other a fresh one. The third round took the first kind before the second, and at these steps it then took the first kind alone. It now takes the two in turn. A check was added that goes through the places of 208 cells and fails on the old places; the drift with 20 million particles on a laptop went from 0.9972 of the exact rate to 1.0012, against 1.0003 by its step and 1.0006 for Bird's scheme; every check was made again; and the runs of the third order were made again. The first ones are kept in the files of the first run. The numbers of step 13 stand, since its gas has one law for the two; made again they would differ within their scatter. The solver draws the particles of a group at random and never had the fault.

### What step 14 shows

**The flows of the solver's other tests run on a graphics processor with a billion particles (the vortices with 12 million) and give the solver's numbers, for Bird's scheme and for the third order alike, in four gases and in a mixture. The third order is ahead of the faster Bird by 1.04 to 1.28 times for a whole step in cells of 500 to 2500 particles, by 1.1 to 1.5 in larger cells, and by 2.1 to 2.2 where a step is its collisions alone. In hard spheres in cells of 500 it is level, and in the cells of 42 particles of the vortices it is behind. By the measure of step 13 that is no lead to a modest one in a flow.**

*Accuracy.* What each flow gave, beside the solver's own test. The third column is what the step of the third order is to give where that is known.

| Flow | Particles | Bird in batches | Third order | Its step is to give | The solver |
|---|---:|---:|---:|---:|---:|
| Heat conduction, Maxwell molecules | $10^9$ | 0.9909 | 0.9914 | 1.0008 | 0.991 |
| Heat conduction, hard spheres | $10^8$ | 1.0000 | 1.0000 | 1.0001 | |
| The beam left at 2.25 free paths | $10^9$ | 0.1146 | 0.1143 | 0.1144 | 0.1154 |
| The drift of argon, over the exact rate | $10^9$ | 1.0016 | 1.0013 | 1.0003 | |
| Diffusion of argon and helium | $10^8$ | 1.0010 | 1.0017 | 1.0018 | 1.0037 |
| The torque, speed 1.5409 | $10^9$ | 0.9668 | 0.9678 | 0.9702 | 0.97 |
| Spin-up of the mixture | $10^9$ | 68.21 | 68.25 | | 68.6 |
| Separation of the mixture | $10^9$ | 170.2 | 170.2 | | 170.5 |
| Argon at the wall in the end | $10^9$ | 1.4695 | 1.4693 | 1.4694 (the law) | |

The steps are $\zeta=0.3$. The solver's column is its third order for the beam (with an error of 0.0007) and for the diffusion (0.0026), every method for the heat conduction and the torque, and a very short step for the mixture. In every row the third order and Bird's scheme agree to two parts in a thousand or nearer. Nanbu's scheme, which is as fast as the third order, has 0.942 for the heat conduction, 0.0779 for the beam, 1.100 for the drift, 0.924 for the diffusion, 0.922 for the torque and 69.95 and 175.6 for the mixture. The heat conduction of Maxwell molecules is a hundredth under the theory for every contestant, as in the solver; in hard spheres at a hundred million particles it is not. The torque is 0.1 to 0.4% under the equations with the gas of the step for all four contestants, at all four speeds, which is not of a scheme; the vortices below say what it is likely to be of.

*The viscosity of the four gases.* The shear wave with a hundred million particles at $\zeta=0.3$, over the theory's.

| Gas | Bird in batches | Nanbu | Nanbu in 16 | Second order | Third order |
|---|---:|---:|---:|---:|---:|
| Hard spheres | 1.0030 | 0.9708 | 1.0017 | 1.0041 | 1.0027 |
| Variable hard spheres | 1.0033 | 0.9527 | 1.0003 | 1.0045 | 1.0030 |
| Variable soft spheres | 1.0034 | 0.9473 | 1.0002 | 1.0050 | 1.0031 |
| Soft Maxwell molecules | 1.0023 | 0.9259 | 0.9983 | 1.0067 | 1.0025 |

The errors are 0.0001 to 0.001. The solver's Test 5 has 1.0030 for hard spheres at a short step. The soft spheres, which have no test in the solver, give the viscosity of their theory to the third of a hundredth that the other gases give theirs, and for soft Maxwell molecules that theory is exact.

*The vortices.* Twenty copies of the solver's gas of 600 000 particles, 12 million in all, to the time 20 000, at four speeds of the inner cylinder. The strength of the rings in the end over the speed of the cylinder, with the solver's Test 11 in brackets (two runs each), and the critical speed.

| Speed | Bird, a thread to a cell | Nanbu | Second order | Third order |
|---:|---:|---:|---:|---:|
| 1.5 | no rings | no rings | no rings | no rings |
| 1.9 | 0.0268 (0.0270) | 0.0299 (0.0299) | 0.0262 (0.0264) | 0.0263 (0.0264) |
| 2.1 | 0.0314 (0.0314) | 0.0337 (0.0336) | 0.0309 (0.0306) | 0.0310 (0.0311) |
| 2.3 | 0.0343 (0.0343) | 0.0364 (0.0363) | 0.0340 (0.0337) | 0.0340 (0.0340) |
| Critical speed | 1.616 (1.609) | 1.560 (1.559) | 1.631 (1.618) | 1.628 (1.624) |

The errors of the strengths are 0.00003 to 0.00006 here and 0.0001 to 0.0003 in the solver; the equations give 1.628 for the critical speed. At the speed 1.5 no copy of any contestant has rings, and at 1.9 and above all twenty have one ring between the mirrors, grown to its end. The rings grow at the rates 0.00068, 0.00108 and 0.00140 for Bird's scheme (the solver: 0.00071, 0.00105, 0.00140) and 0.00062, 0.00101 and 0.00138 for the third order (0.00063, 0.00103, 0.00139). Nanbu's scheme, whose gas is less viscous by its step, has stronger rings and a critical speed 3.5% lower, here as in the solver. The torque with rings is 1.25, 1.36 and 1.45 times that of the flow without them for Bird's scheme and for the third order, where the solver has 1.27, 1.38 and 1.46; and without rings, at 1.5, it is 1.00 where the solver has 1.01 to 1.02. So the torque reads 1 to 1.6% under the solver's for every contestant. The likely cause is the measure and not the gas: here the torque is a sum over the velocities of the particles, and what a collision carries from one partner to the other across a cell is not in such a sum, where the solver counts what reaches the wall. For cells of half a mean free path, as these are, that is known to be a few parts in a hundred of the viscosity, and for the cells of a sixth of a mean free path of the torque above it is a third of a hundredth, which is what that torque is under its equations. It was not run down further. In the cells of 42 particles a run of Bird's scheme with a thread to a cell is at its end in 182 to 190 s and the third order in 211 to 226: the third order has 0.85 of its speed.

*Speed.* A billion particles at $\zeta=0.3$, milliseconds for a whole step on the H100 (the vortices on the B200), and how many times the third order is ahead of the faster Bird.

| Flow, gas, particles in a cell | Bird, a thread to a cell | Bird in batches | Nanbu | Nanbu in 16 | Second order | Third order | Ahead, whole step | Ahead, collisions alone |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sheared, hard spheres, 500 | 74.4 | 93.0 | 74.8 | 79.9 | 75.4 | 75.8 | 0.98 | 0.93 |
| Sheared, hard spheres, 50 000 | 77.1 | 94.2 | 67.0 | 74.9 | 68.6 | 68.9 | 1.12 | 1.66 |
| Sheared, hard spheres, 5 million | 1444 | 111.2 | 72.1 | 75.9 | 72.7 | 72.8 | 1.53 | 3.55 |
| Sheared, variable hard spheres, 500 | 82.9 | 95.6 | 75.5 | 83.3 | 76.6 | 76.8 | 1.08 | 1.28 |
| Sheared, variable hard spheres, 50 000 | 82.1 | 100.2 | 69.1 | 80.4 | 72.3 | 72.6 | 1.13 | 1.60 |
| Sheared, variable soft spheres, 500 | 85.1 | 96.9 | 77.6 | 85.3 | 78.6 | 78.8 | 1.08 | 1.27 |
| Sheared, variable soft spheres, 50 000 | 86.8 | 101.6 | 70.4 | 82.0 | 73.4 | 74.0 | 1.17 | 1.76 |
| Heated, Maxwell molecules, 500 | 103.5 | 103.9 | 78.4 | 89.8 | 79.5 | 80.6 | 1.28 | 1.98 |
| The beam, Maxwell molecules, 2500 | 177.3 | 177.8 | 152.9 | 163.2 | 154.7 | 154.5 | 1.15 | 1.89 |
| Adrift, argon and helium, 1000 | 57.4 | 52.6 | 16.8 | 41.7 | 22.1 | 23.6 | 2.23 | 2.23 |
| Adrift, argon and helium, 100 000 | 66.8 | 55.5 | 20.6 | 45.5 | 25.2 | 26.5 | 2.09 | 2.09 |
| Left to mix, argon and helium, 800 | 173.1 | 175.0 | 148.5 | 164.2 | 149.0 | 150.7 | 1.15 | 2.08 |
| Spun up, argon and helium, 2000 | 183.4 | 186.9 | 163.0 | 178.0 | 165.0 | 165.5 | 1.11 | 2.00 |
| Two cylinders, variable hard spheres, 500 | 92.5 | 107.8 | 88.7 | 94.1 | 89.3 | 89.3 | 1.04 | 1.15 |
| Two cylinders, variable hard spheres, 5 million | 2306 | 129.1 | 88.7 | 92.9 | 89.0 | 89.3 | 1.45 | 2.93 |
| The vortices, variable hard spheres, 42 | 58.4 | 93.5 | 79.5 | 99.0 | 80.3 | 80.7 | 0.72 | 0.28 |
| The vortices, variable hard spheres, 69 444 | 85.5 | 73.2 | 63.0 | 65.5 | 63.2 | 63.5 | 1.15 | 1.74 |

Three things set the lead. *The share of the collisions.* The beam, the mixing and the mixture spun up take half a flight on each side of the collisions, so a step has two flights and puts the particles side by side twice; the collisions are then 14 to 16% of the third order's step, and collisions that are twice as fast make a step 1.11 to 1.15 times as fast. With no flight the step is the collisions, and the lead is the 2.1 to 2.2 of step 12 in many cells. *Pairs that are turned down.* In hard spheres at this bound three pairs in four are turned down, and a pair turned down costs a thread little. Bird's scheme with a thread to a cell gains the most of that: its step in cells of 500 is 74 ms in hard spheres where it was 102 in Maxwell molecules, and the third order, at 76 where it was 75, is level with it. *The size of a cell.* In cells of 50 000 and more a thread to a cell is slow, the batches are Bird's best, and the lead is 1.12 to 1.53. In the cells of the vortices, of 42 particles, a thread to a cell makes the few pairs of its cell faster than the rounds find theirs, as in the cells of 50 of step 13, and more so here.

*To the end of a flow.* The runs to their end were timed too, against Bird's scheme in batches alone, since a thread to a cell was not run to the end: 1.29 for the heated gas, 1.19 for the torque, 1.15 for the mixing, 1.13 for the mixture spun up (674 s of an H100 against 760 for the billion particles to the time 800), 1.30 to 1.38 for the shear waves. Where a thread to a cell is Bird's faster way, the table above is the measure.

**What it does not show.**

- The vortices with a billion particles to their end. They were run with 12 million, as twenty copies of the solver's gas.
- The torque to better than its measure. A sum over the velocities of the particles leaves out what a collision carries across a cell, and reads 0.3% low in cells of a sixth of a mean free path and 1 to 1.6% low in cells of a half.
- A lead that step 13 did not have. In the flows of the solver's tests a whole step of the third order is 1.0 to 1.3 times as fast as the faster Bird in cells of 500 to 2500 particles. The 1.3 of step 13 was the upper end.
- Soft spheres against anything but their theory, which outside Maxwell molecules is a first approximation.
- A flow in three dimensions, or a gas with inner energy or reactions.
- That the bound is the best for either side. A bound for each cell, as flow codes have, would turn down fewer pairs; it would give the third order longer steps in time and change Bird's scheme little.

**What step 14 is worth for the use of the method.** It says that the result of step 13 was not of one gas and one flow, in both of its halves. The third order is as accurate as Bird's scheme in every flow of the solver's tests that was run, in gases whose pairs are turned down and in a mixture of unlike masses, with a billion particles; and its lead for a whole step is small, smaller than in step 13 where the collisions are less of a step. And it found a fault that Maxwell molecules could not show, in how these kernels chose the particles of the third round, which a gas of one law for both particles of a pair hides.

### The experiment of step 15, as built

Step 15 is the fourth part of the folder [gpu](gpu) ([gpu/README.md](gpu/README.md), fourth part, has what each file holds). Step 12 made a collision costly by turning its relative velocity in ten thousand small turns, the same for every pair, and found H-DSMC three times as fast as Bird's scheme there; step 13 found 1.75 in a flow. Step 15 asks whether that holds for a collision that is costly in earnest.

**The gas.** Atoms of argon at about 300 kelvin that pull and push each other by the force of Lennard-Jones, at a temperature of 2.5 times the depth of its well. The force is cut at 2.5 widths of the atom and the energy shifted to end there at nought, so a pair that passes farther apart does not turn at all and the cut is the gas, not an error of it. Pairs are counted as those of hard spheres 2.5 widths across, for one bound at 8 thermal speeds; a pair collides if a uniform number times the bound is under its relative speed, and about 28 in a hundred do. A pair that collides is given how far apart it would pass, and its path is followed by the velocity Verlet scheme from where the force begins to where it ends: 378 steps in the mean and 4644 at the most, in strides of a hundredth of a width. The relative velocity is turned by the angle of the path. A second pace, of steps of one length of way, has 341 steps in the mean and 1484 at the most.

**The theory.** The angle of a pair by quadrature, the integrals of Chapman and Enskog over it, and the viscosity and the heat conduction in the second approximation. The collision integral agrees with the table of Hirschfelder, Curtiss and Bird at five temperatures to four parts in ten thousand with the force cut at six widths; cut at 2.5 it is 1.0902 where the table has 1.093.

**Only the pairs that collide are given to the costly threads.** Whether a pair collides is settled by its own random numbers, so the pairs of a round or of a batch are asked ahead, those that collide are put side by side, and a thread is started for each of them alone. It is built for the rounds and for Bird's batches alike, leaves the gas of every other way bit for bit, and each contestant is timed in all its ways with the fastest kept.

**The checks.** 62 on every card before its runs: the 39 of the flow and 23 of this gas. The collision integrals against the table; the angles of the paths against the quadrature, to a ten-thousandth by time and eight by way; pairs at three relative speeds that collide as often as their speed says and turn as the theory says; momentum and energy kept to 15 digits; and one gas bit for bit in eleven ways of making the collisions. On a small card the shear wave with 4 million particles gave 1.0019 and 1.0015 of the theory's viscosity for Bird's scheme and the third order, within half a scatter.

**The runs.** 198, in five blocks: *P1* the size of the gas, a hundred thousand particles to a hundred million in cells of 500; *P2* cells of 50 to 50 000; *P3* Bird's scheme at steps two to thirty-two times as long and the orders at their longest; *P4* paths in strides a quarter as long, for a collision four times as costly; *P5* the shear wave of 50 million particles to its end, for the viscosity of every contestant at every step it was timed at. All on H100 cards: 16 minutes for the timings and 44 for the waves.

**What was fixed ahead of the runs.** The measure of step 13: a whole step against the faster of Bird's two ways, 1.5 times or more a win, 1.15 to 1.5 a modest lead. And three things that could spoil it were named: paths of unequal cost, small cells, and a card that is full.

**What was changed after a rehearsal, and why.** A rehearsal on small cards showed that Bird's scheme at a step eight times as long made a unit of the time of the gas for 0.6 of the cost. Steps of sixteen and thirty-two times were added, each with its shear wave, so that the step at which Bird's scheme stops being as accurate is measured and not chosen. Bird's scheme with one thread to a cell was left out of cells of more than 500, where it was a hundred times behind.

### What step 15 shows

**With a collision followed along its path the third order is 1.2 to 1.9 times as fast as Bird's scheme at an equal step, and level with it at equal accuracy (0.9 to 1.2), because Bird's scheme takes a step eight times as long with the same viscosity. The second order is 1.3 to 1.5 times as fast at equal accuracy. The three of step 12 does not carry over to a real force.**

*Accuracy.* The viscosity of the shear wave with 50 million particles, over the theory's. The scatter of one run is near 0.001.

| | Step | Viscosity | By its step | Seconds to the end |
|---|---|---|---|---|
| Bird's scheme | 0.3 | 1.0027 ± 0.0007 | 1.0000 | 161 |
| Bird's scheme | 1.2 | 1.0034 | 1.0002 | 111 |
| Bird's scheme | 2.4 | 1.0027 | 1.0007 | 117 |
| Bird's scheme | 4.8 | 1.0045 | 1.0027 | 149 |
| Bird's scheme | 9.6 | 1.0141 | 1.0107 | 233 |
| Third order | 0.3 | 1.0026 ± 0.0002 | 1.0000 | 115 |
| Third order | 0.4 | 1.0022 | 1.0000 | 99 |
| Second order | 0.3 | 1.0035 | 1.0000 | 109 |
| Second order | 0.5 | 1.0016 | 1.0001 | 86 |
| Nanbu's scheme | 0.3 | 0.9969 | 0.9944 | 103 |
| Nanbu's scheme | 0.5 | 0.9919 | 0.9907 | 83 |
| Nanbu's scheme in 16 steps | 0.3 | 1.0029 | 0.9997 | 195 |

Every contestant reads a quarter of a hundredth over the theory, as the gases of step 14 did in this wave, and over that each has what its step says. With the paths by way Bird's scheme has 1.0032 and the third order 1.0017.

*Speed at an equal step.* A whole step at 0.3, in milliseconds, with the paths in steps of time.

| Particles, cells of | Bird, a thread to a cell | Bird in batches | Nanbu | Second order | Third order | Third order over the faster Bird |
|---|---|---|---|---|---|---|
| $10^5$, 500 | 5.52 | 1.07 | 0.48 | 0.71 | 0.90 | 1.19 |
| $10^6$, 500 | 5.81 | 1.35 | 0.57 | 0.85 | 1.01 | 1.33 |
| $10^7$, 500 | 6.54 | 5.06 | 1.81 | 2.46 | 2.70 | 1.87 |
| $10^8$, 500 | 24.2 | 18.1 | 14.0 | 14.5 | 14.9 | 1.21 |
| $10^7$, 50 | 3.30 | 4.85 | 2.65 | 2.55 | 2.67 | 1.24 |
| $10^7$, 5000 | | 5.01 | 2.01 | 2.63 | 3.06 | 1.64 |
| $10^7$, 50 000 | | 4.42 | 2.65 | 2.85 | 3.23 | 1.37 |
| $10^7$, 500, a stride a quarter as long | 23.1 | 9.26 | 4.30 | 5.52 | 6.94 | 1.33 |

*Speed at equal accuracy.* Seconds of the card for a unit of the time of the gas, ten million particles in cells of 500: Bird's scheme 0.36 at the step 0.3, 0.19 at 2.4 and 0.17 at 4.8; the third order 0.18 at its longest step, the second order 0.12, Nanbu's scheme 0.10. Against Bird's scheme at the best of its steps the third order has 0.94 there, 1.05 with a million particles and 1.19 in cells of 50 000, and 1.12 in the shear wave to its end; the second order has 1.4 to 1.5, and 1.29 in the wave.

Four things set this.

- **A round waits for its slowest path.** A path can be twelve times as long as the mean. A round of H-DSMC holds a third of the collisions of a step and so some of the longest; Bird's late batches are small and seldom do. Where every collision cost the same, a round and a batch took the same time.
- **Sorting out the pairs that collide helps Bird's batches as much.** 72 pairs in a hundred are turned down, and a thread that is started for one of them idles through a wave. Both schemes gain from starting no such thread.
- **A full card.** With a hundred million particles a step is bound by the work in all and not by its waves, and the lead is 1.2.
- **The longest step of H-DSMC is counted in the pairs that are asked, and a real force asks many.** A sphere 2.5 widths across at 8 thermal speeds has twenty pairs for each collision that a hard sphere of the same viscosity would make. The longest step of the third order is then a sixty-seventh of the time in which the gas loses its stress. Bird's scheme at a step eight times as long has the same viscosity to the scatter, and at sixteen times is off by a fifth of a hundredth.

A collision four times as costly does not widen the lead (1.3 to 1.7), since the collisions are three quarters to nine tenths of a step already. Steps of one length of way, which cut the longest path to a third, cost more each and made a whole step 1.8 to 2.7 times as long for every contestant.

**What step 15 does not show.**

- A molecule that spins or reacts. Its collisions would cost more; the stride a quarter as long says that a costlier collision alone does not change the lead.
- A bound for each cell, or a force cut nearer. Either would have fewer pairs asked for a collision, and the longest step of H-DSMC would be that much longer in the time of the gas. With the bound at 5 thermal speeds, not 8, it would be 1.6 times as long.
- A flow whose step is set by its flight. Where the cells are so small that Bird's scheme cannot take a step eight times as long either, the comparison is that of an equal step.

**What step 15 is worth for the use of the method.** It closes the best case that steps 12 and 13 left open. A costly collision was where H-DSMC was three times as fast, and with a real force it is not: the third order is as fast as Bird's scheme at the accuracy of Bird's scheme, and the second order a third faster. And it names a cost of the method that Maxwell molecules hide: a scheme whose longest step is counted in the pairs it asks pays for every pair that a long force makes it ask.

### The experiment of step 16, as built

Step 16 is the fifth part of the folder [gpu](gpu) ([gpu/README.md](gpu/README.md), fifth part). Step 15 left the third order level with Bird's scheme at equal accuracy, and named two things that held it there: the longest step of an order is short in the time of this gas, and a round waits for its slowest path. Step 16 completes the way H-DSMC is computed on such a machine with an answer to each, for any order, and asks of each order by itself whether it is then ahead of Bird's scheme at the accuracy of Bird's scheme.

**A step in parts.** A step of the flow of 2.4 is made as six collision steps of 0.4 for the third order, five of 0.48 for the second and three of 0.8 for Nanbu's scheme, each within the longest step of its order, and the particles fly and are put side by side once for all of them. The parts are steps of H-DSMC as the article has them. The step of the flow is then the 2.4 that Bird's scheme takes, with the error of taking flight and collisions in turn that Bird's scheme has there.

**Rounds that do not wait.** Each path is given a budget of steps in its round, 300 to 600 where the mean path has 378. A pair whose path is not at its end by then is carried: written down with how far it came, and gone on with beside the pairs of the rounds that follow. The gas is to be the one that the rounds leave when each waits, so a particle of a carried pair is in no later pair until the carried one is made: a later pair that holds it is kept back and carried too. Two numbers for each particle keep the order, the turns asked of it and the turns served. The carried pairs go from part to part and are all made before the particles fly.

**Bird's scheme, for comparison,** is run in the two ways of steps 12 to 15: one thread to a cell, and in batches made one after another, each when the one before it is done, at the steps 1.2, 2.4 and 4.8 with the fastest kept.

**One compiled copy of the collision.** A graphics processor's compiler joins a product and a sum into one rounding where it sees fit, and not alike in every place that a function is written into. A pair gone on with by another kernel than the one that began it came out with other last digits on the card, and not on a laptop. The collision of this gas is now compiled once and called from every kernel, of Bird's scheme too. On small cards that cost every contestant 7 to 12 hundredths of its speed.

**The checks.** 71 on every card before its runs: the 39 of the flow and 32 of this gas. Those that are new: every order leaves the same gas bit for bit by rounds that wait and by rounds that do not, with a budget of 50 steps, at which most pairs are carried, and of 600, at the step 0.3 and at 2.4 in parts, in cells of 40 and of 3000; and the pairs carried are counted at three budgets, with no particle held when a step is over.

**The runs.** 68, in two blocks: *P6* a whole step at a million, ten million and a hundred million particles in cells of 500 and at ten million in cells of 50 and 50 000, for each order with its step in parts and its rounds waiting, the same with every way open to it, Bird's scheme with one thread to a cell and in batches at three steps, and at ten million the orders at their longest step without parts and in six parts; *P7* the shear wave of 50 million particles to its end for nine of them. On H100 cards, each size on one card: 9 minutes for the timings and 18 for the waves.

**What was changed after the first runs, and why.** As first built, the rounds that do not wait were no faster on the H100 than those that wait. The processor asked the card three times a round how many pairs there were, and the pairs still carried lay scattered among those made already, each holding a group of threads to itself. They were built again: the pairs that pass are counted on the card, the pairs still carried are written side by side into a second list each round, and the processor asks the card once a round. The checks are the same and pass. The runs were made again; the shear waves of the first build are kept, as a second sample of each viscosity.

### What step 16 shows

**With its step in parts and its rounds not waiting, the third order is 1.7 times as fast as Bird's scheme in batches at the viscosity of Bird's scheme, with a million and with ten million particles and in the shear wave of fifty million to its end, and 1.4 times with a hundred million. The second order is 1.8 to 2.3 times as fast, and 1.4 with a hundred million. Step 15 had 0.9 to 1.2 and 1.3 to 1.5.**

*Accuracy.* The viscosity of the shear wave with 50 million particles, over the theory's, in two runs of each. A wave on the card is not the same to the bit from run to run, since the particles of a cell are put side by side in the order that their threads come; two runs are two samples, and the scatter of one is near 0.001.

| | Step | Viscosity, two runs | By its step | Seconds to the end |
|---|---|---|---|---|
| Bird's scheme | 1.2 | 1.0014, 1.0008 | 1.0002 | 133 |
| Bird's scheme | 2.4 | 1.0031, 1.0023 | 1.0007 | 134 |
| Third order, in six parts | 2.4 | 1.0016, 1.0020 | 1.0007 | 77 |
| Second order, in five parts | 2.4 | 1.0033, 1.0019 | 1.0007 | 74 |
| Second order, in six parts | 2.4 | 1.0017, 1.0037 | 1.0007 | 76 |
| Nanbu's scheme, in three parts | 2.4 | 0.9895, 0.9886 | 0.9857 | 67 |
| Nanbu's scheme, in six parts | 2.4 | 0.9948, 0.9958 | 0.9932 | 70 |
| Third order, at its longest step | 0.4 | 1.0006, 1.0041 | 1.0000 | 111 |
| Second order, at its longest step | 0.5 | 1.0028, 1.0033 | 1.0001 | 96 |

The second and the third order in parts have the viscosity of Bird's scheme at the same step, to the scatter. Nanbu's scheme is a hundredth under in three parts and half a hundredth in six, which is what its step says. The seconds are those of the second runs, all on one card: the third order is 1.73 times as fast as Bird's scheme there, the second order 1.78.

*Speed.* Seconds of the card for a unit of the time of the gas, with the step 2.4 in parts, and how many times as fast as Bird's scheme in batches at the best of its three steps on the same card.

| Particles, cells of | Bird, a thread to a cell | Bird in batches | Third order | Second order | Nanbu's scheme | Third order over Bird in batches | Second order | Nanbu's |
|---|---|---|---|---|---|---|---|---|
| $10^6$, 500 | 0.481 | 0.0670 | 0.0398 | 0.0288 | 0.0172 | 1.69 | 2.33 | 3.90 |
| $10^7$, 500 | 0.492 | 0.175 | 0.102 | 0.0913 | 0.0779 | 1.71 | 1.91 | 2.24 |
| $10^8$, 500 | 1.51 | 0.963 | 0.688 | 0.692 | 0.668 | 1.40 | 1.39 | 1.44 |
| $10^7$, 50 | 0.195 | 0.177 | 0.107 | 0.0983 | 0.0843 | 1.65 | 1.80 | 2.10 |
| $10^7$, 50 000 | | 0.185 | 0.0959 | 0.0887 | 0.0720 | 1.93 | 2.08 | 2.57 |

Against Bird's scheme with one thread to a cell the third order is 12 times as fast with a million particles, 4.8 with ten million, 2.2 with a hundred million and 1.8 in cells of 50.

*What each of the two gives.* With ten million particles in cells of 500, against Bird's scheme in batches: the third order at its longest step 1.00; in six parts with its rounds waiting 1.22; in six parts with no round waiting 1.71. The second order: 1.35, 1.61 and 1.91. Nanbu's scheme: 1.59, 2.24 and 2.24. Within one run on one card, not waiting made a whole step of the third order 1.6 times as fast with a million particles, 1.5 with ten million and 1.07 with a hundred million; of the second order 1.5, 1.2 and 1.0; of Nanbu's scheme 1.1, 1.0 and 1.0. One to seven pairs in a hundred were carried at budgets of 500 and 600 steps, which were the fastest in every run but one, and fourteen at 400.

Two things set this.

- **A step in parts takes the flight out of the count.** The flight and the putting side by side are a fifth of a step of the third order at its longest step, and are made once in six.
- **Not waiting pays where a round is bound by its slowest path.** That is so up to ten million particles on this card. A higher order has more rounds and fewer pairs in each, so its rounds wait more and it gains more. With a hundred million particles a step is bound by the work in all, and a budget only saves the threads that idle beside a long path in their own group.

**What step 16 does not show.**

- A build without the single compiled copy. It cost every contestant 7 to 12 hundredths on small cards. On the H100 the wave of Bird's scheme took 15 to 19 hundredths longer than in step 15 and those of the orders 12 to 14, on other cards. Against the 111 seconds that Bird's scheme took in step 15, the third order's 77 is 1.45.
- More than one run of a timing, and more than two of a viscosity.
- A gas with fewer pairs asked for a collision, a molecule that spins, or a flow whose step is set by its flight: as step 15.

**What step 16 is worth for the use of the method.** Step 15 closed the best case of steps 12 and 13: with a real force the third order was level with Bird's scheme at equal accuracy. Step 16 opens it again with two things in the way the method is computed, which leave what it computes as it is. An order of H-DSMC whose step is made in parts, and whose rounds do not wait for their slowest collision, is 1.4 to 1.9 times as fast as Bird's scheme in batches at the viscosity of Bird's scheme for the third order, and 1.4 to 2.3 for the second, and 2 to 12 times as fast as Bird's scheme with one thread to a cell in cells of 500.

### Rules of every comparison

- **Equal work.** Every method makes $N\zeta/2$ collisions a step, so two methods at the same $\zeta$ have done the same work.
- **Three steps:** $\zeta=0.1$, 0.3 and 0.5. The last is the longest the third order can take.
- **Scatter.** Every number is the mean of several runs that differ only in their seed, reported with its spread. A difference between two methods counts only where it is larger than that spread.

## 8. Checks to pass before any test is trusted

These are known answers. Build them as unit tests first.

**The probabilities**

- Order 2: $1-\zeta+\tfrac12\zeta^2$, $\;\zeta-\tfrac32\zeta^2$, $\;\zeta^2$.
- Order 3: $1-\zeta+\tfrac12\zeta^2-\tfrac16\zeta^3$, $\;\zeta-\tfrac32\zeta^2+\tfrac76\zeta^3$, $\;\zeta^2-2\zeta^3$, $\;\zeta^3$.
- Order 4 at $\zeta=0.3$: 0.74084, 0.19144, 0.05288, 0.00675, 0.00810.
- For every order to 8: the sum is 1; the share of $f_{m-1}$ is $\zeta^{m-1}\bigl(1-\tfrac{m+1}{2}\zeta\bigr)$; all shares are nonnegative exactly for $\zeta\le2/(m+1)$; as $m$ grows they tend to $e^{-\zeta}(1-e^{-\zeta})^j$.

**The counts**

- Order 2, $N=1000$, $\zeta=0.3$: 105 collisions in round 1 and 45 in round 2.
- For every order: the counts add up to $N\zeta/2$, and they leave group $k$ with $N a^{(m)}_k$ particles at the end of the step.
- In the solver, at every step of every cell: no group is asked for more particles than it holds, and each group above the first is left within eight particles of $N a^{(m)}_k$ (within six in a cell of thousands). Over the steps of a cell each holds $N a^{(m)}_k$ to within eight particles in all, at the longest step of the order as inside it, in a cell of 4 particles as in one of 4000, and in a cell whose number of particles changes from step to step. The collisions come to $N\zeta/2$ on average.

**One cell of Maxwell molecules** (time in mean collision times, unit temperature)

- A gas hotter along one axis than across it: the anisotropy $T_x-(T_y+T_z)/2$ decays as $e^{-t/2}$. One step of order $m$ leaves $\sum_{k\le m}(-\zeta/2)^k/k!$ of it. At $\zeta=0.3$ the error of one step, as a share, is 1.2%, $6.3\times10^{-4}$, $2.4\times10^{-5}$, $7.2\times10^{-7}$ and $1.8\times10^{-8}$ for orders 1 to 5.
- A gas with a heat flux $\tfrac12\langle c_x c^2\rangle$ and no net momentum: the flux decays as $e^{-t/3}$.
- The share of particles that have not yet collided decays as $e^{-t}$. Nanbu's scheme at $\zeta=0.5$ leaves $0.5^n$ after $n$ steps; Bird's scheme follows $e^{-t}$ at any $\zeta$.
- Bird's scheme follows $e^{-t/2}$ in the anisotropy at $\zeta=0.5$, 1 and 2, within the scatter. Nanbu's at $\zeta=0.5$ leaves $0.75^n$.
- Bird's scheme follows the heat flux, $e^{-t/3}$, and the fourth moment of the BKW solution at $\zeta=0.5$ and 2. A step of Nanbu's leaves $1-\zeta/3$ of each.
- In a cell of $N$ particles a pair of Bird's scheme leaves $1-1/(N-1)$ of the anisotropy about the mean velocity of the cell, and a step of $k$ pairs of Nanbu's scheme leaves $1-k/(N-1)$. Both are exact, and are checked in cells of 2, 3, 5, 10 and 20 particles.
- The BKW solution, with $K(t)=1-e^{-t/6}$ and $K\ge3/5$:

$$f(v,t)=\frac{e^{-v^2/2K}}{(2\pi K)^{3/2}}\left[\frac{5K-3}{2K}+\frac{1-K}{2K^2}\,v^2\right]$$

  Its fourth moment is $\langle v^4\rangle=15K(2-K)$.

- Steps needed to follow the anisotropy over one mean collision time to within 0.1%: 126, 5, 2, 3 and 3 for orders 1 to 5 (the higher orders are held up by $\zeta\le2/(m+1)$).
- The particles of each group, taken on their own after one step, have the anisotropy of Eq. (31): $\binom{2j}{j}4^{-j}$ of that of the gas before the step, which is 1, 1/2, 3/8, 5/16 and 35/128 for the groups 0 to 4.
- The share of particles that no step has yet taken falls by $a^{(m)}_0(\zeta)$ in each step.
- In a cell of few particles that is large enough for its order (Section 11) one step leaves the same share of the anisotropy as in a cell of many, to a few parts in $10^5$, in a cell that has run for long and in a cell at its first step. Checked for second order in 4, 6, 10 and 20 particles, third in 8, 20, 50 and 100, fourth in 100 and fifth in 300, at the longest step of the order and for some inside it.
- At the first steps of a new cell each group is left with its share on average, and each round makes the collisions of Eq. (29). This holds for every cell that reports nothing, down to 4 particles, and for tables of shares that are not the article's.
- A cell too small for what is asked of it says so: the step counts the partners that had met, the odd numbers left odd, what was owed and let go, and the collisions not made. No cell that is out reports nothing.
- What a step leaves in the memory of its cell is what its collisions say, group by group, also where collisions had to be left out.
- The tally of a run adds up what its steps report, and passes a run that counted no more than one in a thousand collisions. It passes third order in 20 particles, fifth in 100 and sixth in 300, and fails fourth order in 20 and in 10, third in 7 and second in 3 and in 2.
- The fewest particles given for each order (4, 8, 36, 275 and 1500 for the orders 2 to 6) are borne out by the step: a cell of that many counts nothing at its longest step over 100 000 to a million steps, kept or new, and a cell of clearly fewer does.

**Hard spheres**

- The collision frequency of a particle of speed $c$ in a gas at rest in equilibrium, with $x=\beta c$ and $\beta=\sqrt{m/2kT}$:

$$\frac{1}{\tau_b}=\frac{n\pi d^2}{\beta}\left[\frac{e^{-x^2}}{\sqrt\pi}+\left(x+\frac{1}{2x}\right)\mathrm{erf}(x)\right]$$

  Its mean over the gas must come out as $\sqrt2\,n\pi d^2\bar c$.

- In a gas in equilibrium the collisions that are not dummies come at that mean rate, $\sqrt2\,n\sigma_T\bar c$ for each particle, whatever the order.
- A small anisotropy of the stress decays at the rate $p/\mu$, which is $(16/5\sqrt\pi)\,n\sigma_T\sqrt{kT/m}$ with the viscosity to the first approximation of Chapman and Enskog.

**Every method**

- Momentum and energy of a cell are kept by every collision step, to rounding.
- A gas at rest in equilibrium stays as it is, for every method and order, in cells of 20 particles too: over many cells the second and fourth moments of the velocity do not move.
- H-DSMC of order 1 and the baseline of Nanbu's scheme, which share no code in the collision step, agree within the scatter: in the anisotropy, the fourth moment, the collisions that are not dummies and the particles not selected, for the three gas models, in cells of 200 000 particles and of 10 and 7. Bird's scheme at the same step is told from both.
- In both baselines every two particles of a cell are as likely to be a pair, and Nanbu's scheme pairs the particles of a cell in every way as often. No particle is in two pairs of a step of Nanbu's scheme.
- Both baselines select $N\zeta/2$ pairs a step, to within the one pair that a cell has left over, in a cell whose particles come and go.
- The same seed gives the same result, on every platform the code runs on.

**The gas between two planes**

- Free flight: a particle between periodic ends comes back in at the other end and is counted at every face it crossed; at a mirror its flight is folded and the wall is given twice its momentum.
- A gas at the temperature of its walls stays as it is: the molecules hit a wall at the rate $n\sqrt{kT/2\pi m}$, press on it with $nkT$, and the density at the walls is that of the middle.
- Without collisions, two sliding walls are given the shear stress $n\sqrt{kT/2\pi m}\,(u_1-u_2)$ of free molecules, read at the walls, at the faces and in the gas alike; a hot and a cold wall the heat flux of free molecules, with the gas between them at $\sqrt{T_1T_2}$.
- A wall sends out the share of its beam that it is asked for, at the velocity asked for.
- Between periodic ends the collisions of hard spheres keep the momentum and the energy of the gas to rounding, with Strang's splitting too.
- A gas in equilibrium is left so by the collisions of its cells, for walls and for periodic ends, for each rule of the number density and for both splittings.
- The pairs selected in cells of 10 particles on average are $1+1/N$ of those of one large cell with the particles of the step, the same within 0.2% with one particle fewer, and between the two with a mean over 200 steps.
- **No cell falls in step** (Section 11, item 1). The cells of a gas are sorted by their number of particles, and the collisions they made set against those they were due: for the second and the third order, in cells of 20 and of 100 particles on average, every size of cell makes what it is due, within the scatter.
- A cell that cannot take its step is named, and empty cells are stepped over.

**The gas between two cylinders**

- The cells are rings of the volumes that their radii give, in shells of equal width and of equal volume, and their volumes add up to that of the gap.
- Free flight is a straight line: set against the same flight in Cartesian coordinates, with the angular momentum of each particle kept to rounding. It wraps at periodic ends and folds at mirrors.
- Between two mirrors every particle keeps its energy and its angular momentum, and a particle that touches a mirror without speed towards it slides along it.
- A step is handed the particles of each cell and the memory of that cell.
- A gas at the temperature of its walls stays as it is, with shells of either kind.
- A gas that turns with both cylinders as one body stays so, with collisions and without: no torque on either cylinder, in thin shells.
- Without collisions, an inner cylinder that turns gives each molecule that hits it the angular momentum $R_1U$ and the energy $2T_1+U^2/2-2T_2$ of free molecules, and the same crosses every surface between the shells and reaches the outer cylinder.
- Collisions between mirrors keep the energy, a gas in equilibrium is left so by the collisions of its cells, a cell that is refused is named, and a gas fills a cylinder to its axis evenly.

**A mixture of gases**

- The levelled bounds give every gas of a cell one rate, the largest that a gas has with a bound for each pair; they give dummy collisions only to the gases that collide less often; and with the largest bound for every pair the rate is that of one gas.
- Two gases that are alike are one gas: with the same seed the step of a mixture of two gases of one mass and one collision rate gives the velocities of the step of one gas, to the last digit, for the orders 1 to 4.
- Every collision of two unlike molecules keeps the momentum and the energy of the pair, and a step those of the cell, to rounding, for Maxwell molecules and hard spheres, with a bound for each pair and with the largest for all.
- Every group has the gases in the shares of the cell: the particles of each group after a step, counted by their gas, for the third order at a step of 0.45, with a bound for each pair and with the largest. This is what the derivation of Section 3 rests on.
- The drift between two gases of Maxwell molecules, after one step of the order $m$, is the first $m+1$ terms of the series of $e^{-\nu_D\Delta t}$, and the difference of their temperatures those of $e^{-\nu_E\Delta t}$: orders 1 to 3, with a bound for each pair and with the largest, within the scatter of 12 runs of 500 000 particles.
- A mixture of hard spheres in equilibrium stays so, and one that starts with the gases at two temperatures and a drift comes to one temperature and to rest.
- A bound for each pair and the largest bound for all give the same gas; the first makes fewer dummy collisions.
- The baselines select the pairs of a bound for each pair of gases: of the pairs drawn with the largest bound, the share that the mean bound is of the largest, within the scatter of that many coins, and with Maxwell molecules none of them is a dummy collision.
- The baselines in a mixture: a step of Bird's scheme leaves $e^{-x}$ of the drift and one of Nanbu's $1-x$; alike gases are one gas; momentum and energy are kept.
- In both domains the gas of a particle goes with it through the sorting of every step; a mixture at the temperature of its walls stays as it is, each gas with the pressure $n_skT$ on the wall, with collisions and without; and a mixture that turns with its cylinder as one body stays so, each gas at the rate of the cylinder, at the temperature of the wall and as dense along the radius as the law of a centrifuge has it for its mass.
- The stress of each of two gases of Maxwell molecules in one cell decays as the two linear equations of Section 7 say, for each method at its step, and the viscosity of the mixture is that of one gas where the gases are alike or one of them is all there is.
- Test 7, with 48 runs of 60 000 particles: every point of every curve is within five of its errors of what its method is to give; Bird's scheme and the third order decay at the exact rate; Nanbu's scheme at $\zeta=0.5$ decays 18% too fast and the second order 2% too slowly, each well clear of the exact rate; and for the same collisions H-DSMC selects 1.2% more pairs than Bird's scheme, which is its levelling.
- Test 13, in a tube 100 long: Bird's scheme and the run at a very short step have the diffusion coefficient of Test 7 to 3%, Nanbu's scheme at $\zeta=0.5$ diffuses an eighth too slowly, as its step says, the first mode starts at $2/\pi$, and the gas swings by some parts in a hundred early in the run.
- The equation of diffusion is solved as its series says, and with the coefficient of a method as the first mode of that method decays.
- Test 12, in a cylinder of the radius 15: each of Bird's scheme, Nanbu's and the run at a very short step ends turning with the cylinder to 1%, with the gases apart as the final state has them and each as dense along the radius as the law of a centrifuge says, to 3% and the scatter; the spin-up is the faster of the two; and each method takes the time that its viscosity and its diffusion give it.
- The equations of a slow rotation end as one body with the gases apart as the final state of a slow rotation has them, and twice the viscosity and the diffusion give the same at half the time.
- A run of one case that is refused leaves the runs of the other cases their own.

**The tests of a flow**

- Test 8, with 48 runs: every point of every curve is within 4.5 of its own errors of what the step of its method is to give. At $\zeta=0.5$, two mean free paths of the beam into the gas, Bird's scheme keeps the law, Nanbu's has lost more than half of the beam that should arrive, and the second order lets 13% too much through.
- Test 5, in a narrow gap: the gas of Nanbu's scheme at $\zeta=0.5$ is $1-\zeta/4$ as viscous as that of Bird's, in the sheared gas and in the shear wave, and the gas slips at the walls by some 1.8 mean free paths.
- Test 6: the gas of Nanbu's scheme at $\zeta=0.5$ conducts $1-\zeta/6$ as well as that of Bird's, and at $\zeta=0.6$ its Prandtl number is $0.85/0.9$ of 2/3.
- Test 10: with both splittings the wall has given the gas the momentum of the closed form to 2%, the gas at the wall slips, and the gas far from it is at rest.
- Test 10: the run at a very short step is a little below the closed form, and Nanbu's scheme at $\zeta=0.5$ is below that run by the 4 to 6.5% that its viscosity costs, within the scatter.
- The variable hard spheres have one collision for each molecule in a unit of time, by an integral over the pairs, and are between the other two gases in every coefficient.
- The flow between two cylinders that the equations give: for a gas with even coefficients that sticks, the torque of a slow flow at any speed and the temperature of the closed form, to nine digits; for a slow flow with slip, the closed form; and a fast flow is hotter than its walls, passes more torque, and leaves the work of the inner cylinder as heat at the two walls.
- Test 9, in a narrow gap: the run at a very short step has the torque that the viscosity predicts to 3%, more than a slow flow, and Nanbu's scheme at $\zeta=0.5$ is below that run by the 5 to 8% that its viscosity costs, within the scatter. The velocity, the temperature and the number density across the gap are those of the equations.
- Test 11: a gas too thin for vortices has none, its torque is that of the flow without them, and nothing is said of a growth rate or a critical speed. The gas of Kuhlthau at 13.3 Pa is too thin at any speed by the Reynolds number, and one twice as dense is not. A longer check, not run with the others: vortices form at 2.4 thermal speeds and not at 1.2.
- The critical speed and the growth rate are read rightly from strengths that are made up.
- The same request gives the same flow, whether its runs are made one at a time or ten at once, and another seed gives another.
- The runner takes a request by its parts, writes the result to a file, warns of cells too few in particles for an order, and refuses what it cannot read.
- A flow that cannot be run is refused with the reason. A method that has no room at a step is left out with a note, and so is one that a cell refused in the middle of a run.
- The kernel in a browser gives Test 8 to the last digit as a laptop does.

**The collisions side by side**

- A seed gives the same gas on 1, 2, 3 and 7 processors, for the orders 1 to 5, with the work cut into its usual pieces and into small ones: the velocities, what the cell keeps, the reports, the groups and the next random number.
- A cell below the smallest that is shared out, and a cell of a mixture, come back as the step of the other tests leaves them, to the last digit.
- Every two particles of a cell are as likely to be paired as any other two: in 150 000 steps of a cell of 24 particles cut into many blocks, boxes and runs, every count is within five of its spreads and the counts together are off by no more than chance. The same where too few particles are picked and the picking is done again.
- A coin of the picking is set with its probability, and no coin depends on the one beside it. A picking leaves room for what is wanted and six of its spreads more.
- Every group is left with its share, and no particle is in two pairs of a round, which a step that checks itself looks at for every pair.
- No two particles that have met in a step are paired, but those that the step counts: none in a cell of 80 000, and in cells of a few hundred the count of the step is the count of an independent look.
- One step leaves the anisotropy that its order predicts, each group has the anisotropy of its histories, Eq. (31), many steps relax the anisotropy as the order predicts, hard spheres in equilibrium stay as they are, and the momentum and the energy of the cell are kept.
- The threads: every part of a piece of work is done once, on 1, 2 and 5 threads, and the work stops if a thread fails.
- Bird's scheme in batches: every pair is in the batch after the last that holds one of its two particles; a seed gives the same gas on 1, 2, 3 and 7 processors; a small cell and a mixture are Bird's scheme to the last digit; the first batch holds $(1-e^{-2\zeta})/2\zeta$ of the pairs; the anisotropy relaxes as it does exactly at steps of 0.5, 2 and 3, which rules out the series of the second and third order; and as a method of Test 14 it has no error at any step.
- Test 15 hands back the time of every method on every number of processors, held against Bird's scheme on one; what a seed fixes is the same at every run; and it refuses numbers of processors that it cannot use, a method with no such step, a cell too small to be shared out, and a run with no step to time.
- **The results of every other test are what they were before this step, to the last digit.** Compared with the build before it: Tests 1 to 4, 7, 8 and 14 as they stand, and Tests 5 and 13 made small.

**The time relaxed method and Tests 16 and 17** (step 9)

- The shares of the time relaxed method of the orders 1, 2, 3 and 7 are $(1-\tau)\tau^k$ and $\tau^{m+1}$ and add up to one; a number rounded at random is right on average; and the pairs for each particle are $A_1/2$, $A_1/2+3A_2/4$ and $A_1/2+3A_2/4+11A_3/12$ for the first three orders.
- One step keeps the momentum and the energy of a cell to rounding, for the orders 1, 2, 3 and 6 at steps from 0.05 to 8, in cells of 2 to 5000 particles, of Maxwell molecules and of hard spheres. The particles put in equilibrium keep theirs, and a cell of one particle, or of particles that all have one velocity, is left as it is.
- One step leaves of a stress what the scheme says, for the orders 1, 2, 3 and 5 at steps from 0.3 to 3, within the scatter, which rules out the exact share and the share of the next order; and of the fourth moment of the speed, at the rate 1/3.
- The pairs put to the acceptance test and the particles replaced are what the scheme says, the share of the particles that a step leaves untouched is $e^{-\zeta}$, and no two particles of one family were paired.
- A step of $\zeta=20$ makes no collision and leaves a gas in equilibrium, and a gas in equilibrium stays in it: its fourth moment 15 and its sixth 105.
- The particles replaced keep the stress that their mean velocity carries: where a step replaces every particle of a cell of 2, 8 or 50 particles, a half, an eighth and a fiftieth of the stress about the velocity of the gas is left, and none of the stress about the mean velocity of the cell.
- The order 20 at $\zeta=0.5$ replaces no particle and relaxes a stress as the collision equation does.
- The same seed gives the same step; hard spheres have their dummy collisions; a step of no length does nothing; a mixture and the order 0 are refused.
- As a method of the tests, `trmc-1` to `trmc-8` are read and written as every method is. Tests 1, 3, 5, 14 and 17 take them, and every other test refuses them with the reason.
- Test 16 gives, curve for curve, what Test 5, 9 or 11 gives for the same request; in the sheared gas the exact weights have the viscosity of Bird's scheme at $\zeta$ = 0.5 and 2, where a step of 2 makes both a twelfth more viscous than a step of 0.5; and it refuses to be like any other test.
- Test 17 in one cell: every method has the fourth moment that it is to give, at steps of 0.5 and 2.5; the time relaxed method is nearer equilibrium than the gas is, by more at the longer step and by less at the second order; H-DSMC of the second order is nearer than the time relaxed method of the second order at $\zeta=0.5$; and the pairs and the particles replaced are what the scheme says, to two parts in a thousand.
- Test 17 between two planes: the time relaxed method of the first order at $\zeta=0.5$ has the viscosity of its step, held to that of Bird's scheme in the same gap, with the part in 500 of a stress that the particles replaced keep in a cell of 500 counted in it and said in a note. In a gap that narrow and sheared that fast two things that Test 5 takes to be the same for every method are not, for a gas a fifth less viscous: the width of the cells adds the same viscosity to every gas, and the shear thins a less viscous gas less. Together they raise the ratio by a hundredth, and the check allows for both.
- **The results of every other test are what they were before this step, to the last digit.** Compared with the build before it: Tests 1 to 4, 7, 8 and 14 as they stand, and Tests 5, 9 and 13 made small.

**The bound on the error of a step and Test 18** (step 10)

- The constant of the bound of one step is 3, 13/3, 25/4, 541/60 and 4683/360 for the orders 1 to 5, as `error-bound.md` has it.
- The most that one step is off in total variation, from the probabilities that the collision step reads, is under its bound for every order at every step from the longest down to a thirty-second of it, and nearer to the bound the shorter the step: within 6% of it at the shortest. For the first order at its longest step it is the three numbers that can be written down: $e^{-1}$ of the gas that the step leaves none of, as much of the first group too much, and $(1-e^{-1})^2$ that would have collided twice.
- A group holds of a quantity that relaxes at the rate $\lambda$ what one collision more leaves of the groups below it, which at the rate 1/2 is Eq. (31) and at the rate 1 nothing; and the groups together, with the probabilities of the solver, leave the series of $e^{-\lambda\zeta}$ up to the order, Eq. (34), to the last digits, for the orders 1 to 5 at three steps and three rates.
- The moments of the exact solution of Test 3 obey the equations of Krook and Wu at three times, up to the twelfth moment; a gas in equilibrium has every moment at one and a step keeps it there; a step keeps the particles and the energy; and the fourth moment is left as the series of $e^{-\zeta/3}$.
- A step on those equations is of its order: at half the step the sixth and the eighth moment are off by $2^{m+1}$ times less after one step and by $2^m$ times less at the time 2, for the orders 1 to 4, the slopes within a tenth.
- **The particles give the moments of Krook and Wu.** The first order at the step 1 collides every particle once. In eight cells of 200 000 particles of the gas of Test 3 the fourth, the sixth and the eighth moment after that step are what one collision of every particle gives by those equations, to 0.002, 0.006 and 0.02, each at least five times as far from what it was before the step.
- Test 18, the scheme: every line of the total variation is under its bound; every quantity that relaxes at one rate is off by no more than $(\lambda\zeta)^{m+1}/(m+1)!$ in one step and $\lambda T(\lambda\zeta)^m/(m+1)!$ at the time, and by more than six tenths of the first; the slopes are $m+1$ and $m$ within a tenth; and the eighth moment has the slope $m+1$ too, for the first three orders, where it stays above the last digits.
- Test 18, the particles: in 120 runs of 20 000 particles every point of the first three orders is on what the scheme gives, within five of its errors and half a particle; the first order has the slope of the scheme, near 2 after one step and near 1 at the time, in both quantities; and the second order a slope one higher, in the share that has not collided.
- Test 18 gives the same result for the same request and another for another seed, a method is not changed by what is run beside it, three runs fit no slope and say that nothing stands clear, and a step that does not divide the time is refused with the reason.
- **The results of every other test are what they were before this step, to the last digit**: Tests 1 to 4, 7, 8 and 14 as they stand, and Tests 5, 16 and 17 made small, in one cell, between two planes and between two cylinders.

**Charged particles and Test 19** (step 11)

- The `A` of Nanbu's density is the root of its equation, to twelve digits, for `s` from $10^{-6}$ to 15. A collision keeps the relative speed, turns it by the angle that was drawn, and leans to no side.
- What each way of drawing the angle leaves of the stress of a pair, over 400 000 draws, is its formula; and the term in $s^2$ of the four is 9, 9/2, 3/2 and none, as `charged-particles.md` has them.
- The sums over the pairs of a gas hotter along one axis give twice its stress, and the rate at which the plasma brings the temperatures together at the start is the closed form of Kogan to a part in a million, at four pairs of temperatures. For a small difference at the temperature one it is one: the unit of time of Test 19.
- The gas of the time for which a pair is kept is under the plasma in that rate for every way of drawing the angle, each way less than the one before it, and nearer as the time is halved: by a slope of 0.8 to 1 for the first three, and of 4/3 for the angle made for the stress.
- One step of every particle in one pair leaves, of the difference of the temperatures, what the formula says, for each of the four ways and with pairs kept for 0.2 and for 0.03, in twelve cells of 100 000 particles, within four of its errors.
- Test 19: H-DSMC of the second and third orders leave what Bird's scheme leaves on the same gas; Nanbu's scheme leaves less, which is nearer the plasma; and the way of drawing the angle changes what is left by more than the method does.
- Test 19 gives the same result for the same request, and refuses with the reason another time than its own, the time relaxed method, the exact weights, and a time for which a pair is kept that the step of a method does not divide the time of the test by.
- **The results of every other test are what they were before this step, to the last digit**: Tests 1 to 4, 7, 8 and 14 as they stand, and Tests 5, 16, 17 and 18 made small.

**The tests of one cell**

- Each of Tests 1 to 4 and 14, run with more runs than a page has time for, agrees with what every method is to give by its order within five of its own errors, at every point of every curve, and tells Nanbu's scheme and the second order from the exact answer.
- In a thousand runs of Test 4 the fast particles show the error of Nanbu's scheme at $\zeta=0.5$, by more than 4.5 of its errors and on the series of the exact solution, and none for the third order; the result says so in its notes, and says of the runs of a page that they show none.
- Test 4 gives the same result whether its runs are made one at a time or ten at once.
- One step of a half leaves 1/2, 5/8 and 29/48 of the beam for Nanbu's scheme and the second and third order, where the collision equation leaves $e^{-1/2}$.
- The rate at which a beam of four thermal speeds collides among hard spheres is the closed form of Section 7, which taken over the speeds of a gas in equilibrium gives $\sqrt2\,n\sigma_T\bar c$.
- The gas of Test 3 starts as the BKW solution: unit temperature, a fourth moment of 12.6, and its share of fast particles.
- The share of fast particles that one step of order $m$ gives is the series of the exact solution in the step up to $\zeta^m$. The series is checked against the solution itself and against its slopes at the start.
- The exact weights and Bird's scheme have no error at any step up to $\zeta=3$, every method selects $\zeta/2$ pairs for each particle, and each method stops at its longest step.
- The same request gives the same result; two runs together are the two runs apart; a method is not changed by what is run beside it; a result written as JSON is read back as it was, and so is every number of a request.
- A request that cannot be run is refused with the reason, and a cell too small for its steps is said to be: the result is marked, and a note names the method.
- **The kernel in a browser gives, to the last digit, what the same tests give on a laptop**, for every test as it stands. Checked in Node on every run of `npm test`, and by hand in Chromium, through the worker.
- Thirty-four deliberate faults in the tests themselves (a wrong order, rate, clock, seed, stream, exact answer, spread or count) are each caught by these checks.

## 9. What gets built

1. **The H-DSMC core**: particles, cells, the collision models of Section 5, and the H-DSMC collision step. The step is kept in the four parts that the method itself has, so that any one can be changed without touching the others:
   - **the probabilities**: the shares of the groups for a given $\zeta$. The series of order $m$ and the exact weights are two tables of them, and a later idea may bring a third;
   - **the counts**: the collisions that each round makes on average, from the shares, Eq. (29);
   - **the rounds**: the groups, the draws of a step and the collisions of each round that follow from them, the choice of partners, and the rule for dummy collisions;
   - **the collision of one pair**, which belongs to the gas model.

   New ideas for the method go here, and this is the part of the code that is written to last.

   Nothing that the method lets one choose is fixed in the code, and nothing that follows from a choice is typed in:

   | Input | Computed from the inputs, cell by cell and step by step |
   |---|---|
   | The order $m$, or another table of probabilities | The longest step it can take, $2/(m+1)$ |
   | The time step | The collision fraction $\zeta$ |
   | The gas model and its constants | The bound $(\sigma_T c_r)_{max}$, from the particles of the cell |
   | The volume of the cell and the molecules that a model particle stands for | The number density |
   | The margin of the bound, 1 unless set | The shares of the groups and the collisions of each round |
   | The seed | Every random draw |
   | The memory of the cell, empty at its first step | What the cell carries to its next step |

   A cell keeps a few numbers from one collision step to the next (three for each group: what the group is owed, and where it stands in the two things done by turns). They belong to the cell and not to the step: the solver holds them for each of its cells, and the step itself keeps nothing of one cell for another.

   A cell whose collision fraction is above the longest step of the order is refused with an error. The step is not cut short and not split.

   The same step with the collisions of a round made at once on several processors is a second step of the core (Section 7, Test 15, as built). It fills the same slot, and a small cell or a mixture is handed on to the first.
2. **The baselines**: Bird's scheme and Nanbu's, and since step 9 the time relaxed Monte Carlo method, in a part of their own. They fill the same slot in the solver as the H-DSMC step (in: one cell, its particles, the gas model, the step and the random numbers; out: the cell after its collisions), so that a test names its collision step and nothing else changes. The core does not know the baselines. They depend on it and never the other way round, and the core builds and runs without them. They get what the comparisons need and no more. Built, in `crates/baselines`: the collision step is written there a second time, down to the collision of one pair, and takes from the core only the gas models, the random numbers and the slot.
3. **Domains and boundaries** of Section 6, with both splittings. These belong to the core. Built: the gas between two planes and the gas between two cylinders (Section 6).
4. **A browser build** of the core and the baselines, for the tests that the article runs live in the reader's browser: Tests 1 to 4, 8 and 14. These must run in about a second on a phone, with some $10^4$ to $10^5$ particles. Built for the tests of one cell, in three parts. `crates/tests` holds the tests: a request in, a result out, both as JSON, and the same on every platform. `crates/browser` is the kernel: it compiles the tests to WebAssembly (370 KB) and passes the two texts across the border with the page, and adds nothing. `web/` is the TypeScript: the types of a request and a result, a loader for the kernel, a worker that holds it, and a client that a page calls (`new Hdsmc({ kernel }).run({ test: 1 })`). With the sizes of Section 7 the five tests take 0.25 to 0.4 s each in Chromium on a laptop with an Apple processor; they have not been timed on a phone. Test 8 is the sixth: as it stands (6000 particles in 8 cells, 4 runs, at $\zeta$ = 0.3 and 0.5) it takes 0.8 s in Node on the same laptop. The kernel holds the other tests of a flow too, and says of each test whether it is sized for a page (`browser`); a page lists those.
5. **A command line runner** for the tests that are run ahead of time: Tests 5 to 7, 9 to 13 and 15 to 19. One command for each test, with the method, the step and the seeds as arguments. Before a run it warns if the cells hold fewer particles on average than the order has room in. It does not refuse them: the number holds at the longest step only, and the tally of the run is the judge. Built, as the program of `crates/tests`: `hdsmc-tests 5 --gas hard-spheres --methods bird,hdsmc-2 --steps 0.1,0.3 --seed 7 --runs 16 --out file.json`. Every number of a request can be set by its name. The runs of a test are spread over the processors of the machine, and the result does not depend on how many there are. Test 15 is the one test that is told its processors, `--processors 1,2,4,8`, and whose runs are made one at a time: its numbers are times.
6. **Results as data.** Each run writes one JSON file with the test, the method, $\zeta$, the seeds, every parameter, the version of the code, and the measured quantities with their mean and spread. With them goes the tally of the run: what its collision steps counted, and how much of it in a thousand collisions. A run that counted more than one in a thousand had cells too small for its order, and its test fails. The article draws its figures from these files and never from numbers typed by hand. The files of the tests run ahead of time are in `results/`, with the script that makes them again (`results/make.sh`).
7. **Tests of the code itself**: the checks of Section 8, run on every change.

The fifteen tests sit on top of all of this, and are the only part that knows both the core and the baselines.

Step 12 is apart from all of this: an experiment on a graphics processor, in the folder `gpu`, in C for the card and Python for its host, with checks of its own that are made on the card before every run (Section 7, the experiment of step 12, as built). The crates know nothing of it and take no dependency for it. Step 13 is in the same folder: the flow between two planes on the card, with its flight, its walls and its cells, held against the solver's Tests 5 and 10 (Section 7, the experiment of step 13, as built). Step 14 is there too: the other gases, the mixture and the flows between two cylinders on the card, held against the solver's Tests 5 to 9 and 11 to 13 (Section 7, the experiment of step 14, as built).

The steps beyond the article (Section 10, steps 9 to 11) add to the same parts and change none of them: the exact weights as a method that the flows can be asked for (they are a table of probabilities of the core already), the time relaxed Monte Carlo method as a baseline beside Bird's scheme and Nanbu's, a written proof with its check, and the collisions of charged particles as a collision model with its own baselines. Steps 9 and 10 are built so: the proof is the note `error-bound.md`, and its check is Test 18 with the formulas that it is held to, in `crates/tests`. The one thing step 9 added to the core is a count: a collision step now says how many particles it replaced, which is none for every step but that of the time relaxed method. Step 11 is built so too: its note is `charged-particles.md`, the collisions of charged particles are one more collision model of the core, `hdsmc::charged`, with four ways of drawing the angle of a collision, and the baselines are the ones that were there, since Nanbu's scheme with every particle in one pair is the scheme of Takizuka and Abe and of Nanbu on that model.

**Language.** The core, the baselines, the tests and the runner are written in Rust, compiled natively for the long runs and to WebAssembly for the browser, so that one kernel serves both and the parallel step of Test 15 has real threads where it is compiled natively. In a browser that step has one thread, and Test 15 is refused there. TypeScript is the layer between the WebAssembly build and the page: it loads the kernel, runs a test off the main thread, and hands the article its results with their types. No physics is written in TypeScript.

## 10. Order of work

1. The probabilities, the counts and the checks on them (no particles yet). **Done.**
2. H-DSMC in full, for one gas in one cell, and nothing beside it: the rounds of any order, the three collision models of one gas, the bound and the dummy collisions, and random numbers that are the same on every platform. Its own one-cell checks of Section 8, and a review of the code against Sections 2.5 to 2.8 of the article. **Done.**
3. The two baselines beside it, and the checks of Section 8 that are theirs. **Done.**
4. The browser build, and Tests 1 to 4 and 14. This is part 3.1 and 3.2 of the article. **Done.**
5. One dimension between two planes, walls, both splittings; Tests 5, 6, 8 and 10. With the command line runner come the long runs of the tail of Test 4 (Section 11, item 8). **Done.**
6. The radial and the axisymmetric domains; Tests 9 and 11. **Done**, but for Kuhlthau's measurements (Section 11, item 4).
7. H-DSMC for a mixture, derived and checked first (Section 11); Tests 7, 12 and 13. **Done**: the derivation is in Section 3 and in the article's Section 3.3 (Section 11, item 2), and Test 12 is run scaled down in size, at one thermal speed and at the speed of the article's wall (item 5).
8. The parallel collision step; Test 15. **Done**, on a laptop of ten processors; a machine of many processors is open (Section 11, item 6), and so is what the article's card says of Bird's scheme (item 15).
9. The time relaxed methods beside H-DSMC; Tests 16 and 17. Beyond the article, as are the two steps after it (below). **Done**, with the time relaxed method built from two later texts of its authors and not from the paper of 2001, which could not be opened (Section 11, item 11).
10. A bound on the error of the order $m$; Test 18. **Done**: the proof is in [error-bound.md](error-bound.md), for the collision step of any gas whose collision rate has a bound; what is not proved is that many steps of a cell of $N$ particles stay within a constant over $N$ of it (Section 11, item 12).
11. Collisions of charged particles; Test 19. **Done**, for particles of one kind: H-DSMC carries over as a scheme and is not nearer the plasma than the schemes it was held against ([charged-particles.md](charged-particles.md); Section 7, what step 11 shows; Section 11, item 13). Electrons and ions were not run.

12. The collision step on a graphics processor. **Done**, as an experiment in a folder of its own ([gpu](gpu)), on an H100 and a B200 with up to a billion particles: H-DSMC is 2.8 to 3.0 times as fast as Bird's scheme in batches in one large cell, 1.4 to 2.0 times in many cells at an equal step, and 3 times where a collision is costly and a step holds a hundred thousand of them, at an error under the scatter of the gas; Nanbu's scheme is as fast and far less accurate (Section 7, what step 12 shows; Section 11, items 6 and 15).

13. A whole flow on a graphics processor. **Done**, in the same folder, on an H100 and a B200 with up to two billion particles: the third order is 1.3 to 1.5 times as fast as the faster of Bird's two ways in cells of 500 particles and more, level with it in cells of 50, and as accurate as Bird's scheme at every step; the flow on the card gives the numbers of the solver's Tests 5 and 10 (Section 7, what step 13 shows).

14. The other gases and the other flows on a graphics processor. **Done**, in the same folder, on H100s and a B200 with a billion particles: hard spheres, variable hard and soft spheres and a mixture of argon and helium, in the flows of the solver's Tests 5 to 9 and 11 to 13, give the solver's numbers for Bird's scheme and for the third order alike, the rings of vortices of Test 11 and their critical speed among them; a whole step of the third order is 1.0 to 1.3 times as fast as the faster Bird in cells of 500 to 2500 particles, 2.1 to 2.2 times where a step is its collisions alone, and behind in the cells of 42 particles of the vortices (Section 7, what step 14 shows).

15. A collision that is costly in earnest, on a graphics processor. **Done**, in the same folder, on H100s with up to a hundred million particles: argon by the force of Lennard-Jones, each collision followed along its path, has the viscosity of its theory for Bird's scheme and for the third order alike. The third order is 1.2 to 1.9 times as fast as Bird's scheme at an equal step and level with it at equal accuracy, since Bird's scheme takes a step eight times as long; the second order is 1.3 to 1.5 times as fast (Section 7, what step 15 shows).

16. A step in parts, and rounds that do not wait for their slowest collision. **Done**, in the same folder, on H100s with up to a hundred million particles: the gas of step 15, with a step of the flow made as several collision steps of H-DSMC and one flight, and with the pairs whose paths are long carried from round to round, which leaves the gas of the waiting rounds bit for bit. The third order is 1.4 to 1.9 times as fast as Bird's scheme in batches at the viscosity of Bird's scheme, and the second order 1.4 to 2.3 times (Section 7, what step 16 shows).

Each step ends with its results as data files and its checks passing. The papers that this section and Section 11 name for steps 9 to 11 are to be read before their step is built: the plan has them from their abstracts.

### Beyond the article: what the method is for

Steps 1 to 8 are the fifteen tests of the article. Steps 5 and 6 have answered part of its question already, and the answer sets what comes after.

- **What the flows show.** Every method at every step has the viscosity and the heat conduction that its collision step gives it, to a few parts in a thousand (Section 7, the runs of steps 5 and 6). A collision step that leaves the share $r$ of the stress of a gas gives the viscosity $(x/2)(1+r)/(1-r)$ times the true one, with $x$ the step over the relaxation time of the stress. Nanbu's scheme has $r=1-x$, the second order $1-x+x^2/2$, the order $m$ the first $m+1$ terms of the series of $e^{-x}$, and Bird's scheme $e^{-x}$ itself, for its collisions follow one another within the step.
- **So H-DSMC goes from Nanbu's scheme to Bird's and not beyond it.** At $x=0.5$ the stress that is left is off by $-17.6\%$, $+3.0\%$, $-0.4\%$ and $+0.04\%$ for the orders 1 to 4. What Bird's scheme is left with, $1+x^2/12$, is the error of taking flight and collisions in turn, and every scheme has it. The third order has the same leading term and ties with Bird's scheme; the second order is 11 times nearer than Nanbu's scheme at $\zeta=0.5$ and not nearer than Bird's. No flow of steps 5 and 6 has H-DSMC nearer than Bird's scheme, and step 7 says the same of a mixture: the diffusion coefficient of a method obeys the same formula, with the rate at which the drift between two gases decays in the place of that of the stress (Section 7, what the runs of step 7 show).
- **What it costs.** A tenth more processor time than Bird's scheme at the same step (Test 9 with 100 000 particles at $\zeta=0.3$: 13.2 s for Bird's scheme, 13.6 for Nanbu's, 14.6 and 14.7 for the second and third order), a longest step of $2/(m+1)$, and cells with room for its order.
- **What is known of the others.** Nanbu derived his scheme from the Boltzmann equation (J. Phys. Soc. Japan 49, 2042, 1980), and Babovsky and Illner proved that it converges (SIAM J. Numer. Anal. 26, 1989); Wagner proved the same of Bird's scheme (J. Stat. Phys. 66, 1011, 1992). That the error of the step is of the second order for Bird's scheme and of the first for Nanbu's is known (Garcia and Wagner, Phys. Fluids 12, 2000). The time relaxed Monte Carlo methods of Pareschi and Russo (SIAM J. Sci. Comput. 23, 1253, 2001) also raise the order of Nanbu's scheme, from the Wild sum, whose weights are the exact weights of Section 4; they put a gas in equilibrium in the place of the high terms, and take steps longer than a mean collision time. They are the nearest relative of H-DSMC, and the article has to say what H-DSMC has that they have not.

So what is sure is the ladder from Nanbu's scheme to Bird's and the formula for the error of a flow. What would make the method more than that is one of four things, and each has a step; a fifth step takes the first of them to the machine that it was meant for. Steps 9 and 10 need nothing of steps 7 and 8.

- **Step 8, collisions side by side**; Test 15, of the article. The collisions of an H-DSMC step are made from the velocities at the start of the step, and those of Bird's scheme one after another. If the step of H-DSMC is the faster on many processors at the accuracy of Bird's scheme, that is a use that Bird's scheme does not have. **Done, and it is not such a use on a laptop.** The step of H-DSMC is 2.6 to 3.1 times as fast on four to eight processors as Bird's scheme on one, in one cell of 4 million particles. But the pairs of Bird's scheme fall into a handful of batches that can be made at once as well, and against Bird's scheme made so the second order is 7 to 40% ahead in a cell of 4 to 10 million particles, and behind in a cell of hundreds of thousands (Section 7, what the runs of step 8 show).
- **Step 9, the time relaxed methods beside H-DSMC**; Tests 16 and 17. First the exact weights, which the core has already, as a fifth line of the flows of Tests 5, 9 and 11, and at steps longer than any order can take: a small change, and some hours of runs. Then the method of Pareschi and Russo itself as a third baseline, built from their paper, in one cell and between two planes. What is asked: at the same step and the same cost, which is nearer, and is there a range of steps in which H-DSMC is the one to choose. **Done. H-DSMC is nearer than the time relaxed method of the same order at the steps that it takes, and it is still not nearer than Bird's scheme.** At $\zeta=0.5$ the second order of the time relaxed method is off by 0.133 in the fourth moment of one cell where H-DSMC of the second order is to be off by 0.004, and has a viscosity 7% too low where that of H-DSMC is 1.2% too high, for three quarters of the collisions. At $\zeta=0.1$ in a flow the two are alike to a percent. Past the longest step of H-DSMC the time relaxed method goes on, and gives the viscosity of the step and not of the gas. In cells of few particles it keeps one part in $N$ of a stress at every step, which was not expected and is the price of keeping the momentum of a cell while replacing particles. The exact weights have the viscosity, the torque and the vortices of Bird's scheme at every step that was run, up to two mean collision times (Section 7, what the runs of step 9 show).
- **Step 10, a bound on the error of the order $m$**; Test 18. A proof, written out, that one step of H-DSMC of the order $m$ is off by no more than a constant times $\zeta^{m+1}$, and a run of many steps to a fixed time by a constant times $\zeta^m$: in which measure of the error, for which gases, and with how many particles. Then the check: the slopes $m+1$ and $m$ for the orders 1 to 5. Test 4 has the error of one step in four quantities already; what is new is the proof, the fixed time and the orders up to 5. **Done. The order is proved, with its constants, and the runs show it as far as particles can.** One step is off by $B_m\zeta^{m+1}$ at the most over the whole distribution, with $B_m$ = 3, 13/3, 25/4, 541/60 and 4683/360, and a fixed time by $B_m(e^T-1)\zeta^m$, for any gas whose collision rate has a bound; the stress of Maxwell molecules by $(\zeta/2)^{m+1}/(m+1)!$ in one step and $(T/2)(\zeta/2)^m/(m+1)!$ at the time $T$. The scheme without particles is under every bound with the slopes $m+1$ and $m$ for the orders 1 to 5. The particles are on the scheme at every one of 240 numbers measured: the first and second order with their slopes, the third in the stress at 13 to 19 errors with a slope known to half a unit, the fourth in the particles that have not collided at the time, and the fifth in the count of its first step alone. Not proved: that many steps of a cell of $N$ particles stay within a constant over $N$ of the scheme; the runs show them on it to parts in $10^5$. Hard spheres are covered by the proof and were not run. The bound is of the collision step, so it gives the method a guarantee and no advantage over Bird's scheme, which has no error of that step (Section 7, what step 10 shows; [error-bound.md](error-bound.md)).
- **Step 11, collisions of charged particles**; Test 19. In a plasma every particle is paired once in a step (Takizuka and Abe, J. Comput. Phys. 25, 205, 1977; Nanbu, Phys. Rev. E 55, 4642, 1997; Bobylev and Nanbu, Phys. Rev. E 61, 4576, 2000), so the collisions of a step do not follow one another as in Bird's scheme, and the error of the step is expected to be of the first order. The step has two parts. First, on paper: does H-DSMC carry over? It is built on the collision fraction, the share of the particles that collide in a step, and charged particles all deflect one another a little all the time. If it does not carry over, the step ends there, with the reason written down. If it does: the collision model, the two schemes above as baselines, and Test 19. **Done.** It carries over, and the question of the plan has a plain answer: the schemes of plasma physics make a gas of their own, whose pairs all collide at one rate, and the collision fraction of a step is the step over the time for which a pair is kept. So the model and Test 19 were built. What the test and the note find is that this is not where H-DSMC is ahead: the order of H-DSMC is the order at which it comes to that gas, and the gas is itself off the plasma by the first order of the time for which a pair is kept, which no collision step removes. That the error of the schemes of plasma physics is of the first order was the expectation of this plan, and it is so; what the plan did not see is that it is not an error of the step.
- **Step 12, the collision step on a graphics processor.** Step 8 ran on a laptop of ten processors and left open what a machine of thousands of threads would say (Section 11, item 6). Step 12 runs the collision step alone on such a machine, with a million to a billion particles, against Bird's scheme in batches made as fast as it could be made there, against Bird's scheme with a thread to a cell, and against Nanbu's scheme in one round and in many. What is asked: is H-DSMC ahead of the best of Bird's by 2 times or more at equal error, which was fixed as a win before the runs. **Done. It is, in one large cell and where a collision is costly and a step holds few of them.** With a hundred million particles and more, a step of H-DSMC takes a third of the time of Bird's scheme in batches, and its error at two mean collision times is under the scatter of a billion particles from the third order at $\zeta=0.25$ on. Nanbu's scheme takes the same time, so the speed is that of making pairs in rounds; the orders give the accuracy in three or four rounds where Nanbu's scheme needs a hundred and more, and that is worth 9% with a billion particles and 39 times where a collision costs ten thousand turns and a step holds a hundred thousand of them. In many cells the lead over Bird's scheme is 1.4 to 2.0 times at an equal step, with a larger error of the cell in cells of 100, and with a costly collision and ten million of them a step there is none (Section 7, what step 12 shows).
- **Step 13, a whole flow on a graphics processor.** Step 12 timed the collision step in a gas that does not move, and reckoned that a flow would gain a tenth at the most. Step 13 runs the flow: flight, walls, the putting of the particles side by side, and the collisions of cells that hold what the flow gives them, for three flows of the solver with up to two billion particles. What is asked: is a whole step of H-DSMC ahead of the faster of Bird's two ways by 1.5 times or more at Bird's accuracy, fixed as a win before the runs, with 1.15 to 1.5 a modest lead. **Done. It is a modest lead, and none in small cells.** In cells of 500 particles and more the third order is 1.3 to 1.5 times as fast for a whole step, with collisions twice as fast and the rest of the step shared; in cells of 50 it is level. In a flow it is as accurate as Bird's scheme and not more, since both pay for flight and collisions taken in turn; against Nanbu's scheme, which is as fast, it is the accuracy that it adds (Section 7, what step 13 shows).
- **Step 14, the other gases and the other flows on a graphics processor.** Step 13 ran Maxwell molecules between two planes and said that it showed nothing of a mixture, of a gas whose pairs can be turned down, or of another flow. Step 14 runs them: hard spheres, variable hard spheres, variable soft spheres (which the solver does not have) and argon with helium, in the flows of the solver's Tests 5 to 9 and 11 to 13, with a billion particles. What is asked: do the two halves of step 13 hold there, the accuracy of Bird's scheme and a modest lead in speed. **Done. The first holds, and the second is smaller.** The third order and Bird's scheme agree to two parts in a thousand or nearer in every flow, and both give the solver's numbers; the rings of vortices of Test 11 come at the solver's critical speed, with its strength and at its rate. A whole step of the third order is 1.04 to 1.28 times as fast as the faster Bird in cells of 500 to 2500 particles, level with it in hard spheres in cells of 500, 1.1 to 1.5 in larger cells, 2.1 to 2.2 with no flight, and behind in the cells of 42 particles of the vortices. A first run had the third order off by a quarter of a hundredth outside Maxwell molecules, by a fault in how these kernels chose the particles of its third round; it was mended and the runs made again (Section 7, what step 14 shows).
- **Step 15, a collision that is costly in earnest.** Steps 12 and 13 found H-DSMC furthest ahead where a collision is costly, with a cost that was made up and the same for every pair. Step 15 follows each collision of argon along its path under the force of Lennard-Jones, and asks the same: is the third order ahead of Bird's scheme at an equal step, and at equal accuracy. **Done: 1.2 to 1.9 times at an equal step, and level at equal accuracy.**
- **Step 16, a step in parts and rounds that do not wait.** Step 15 named what held the third order level with Bird's scheme: a longest step that is short in the time of a gas with a real force, and rounds that wait for their slowest path. Step 16 makes a step of the flow as several collision steps of H-DSMC with one flight, and carries a pair whose path is long from round to round, with the gas left bit for bit, and asks of each order whether it is then ahead at the accuracy of Bird's scheme. **Done: the third order is 1.4 to 1.9 times as fast as Bird's scheme in batches and the second order 1.4 to 2.3 times, at the viscosity of Bird's scheme (Section 7, what step 16 shows).**

A step beyond the article ends as the others do, with its results as data files and its checks passing, and with a paragraph here that says what it showed about the use of the method.

## 11. Open decisions

These are not settled. Settle each before the work that depends on it.

1. **What the solver adds to the article's procedure.** Built and checked; what is open is whether the article is to say it. The article asks that the counts leave every group with $N a_k$ particles, and its procedure gives that only where the groups are well filled. Taken as it is written it was out in two places, measured on the anisotropy that one step of Maxwell molecules leaves:
   - *At the longest step*, $\zeta=2/(m+1)$, where the group $m-1$ must end empty: third order at $\zeta=0.5$ was out by $3\times10^{-4}$ in 1000 particles, $2\times10^{-3}$ in 50 and $9\times10^{-3}$ in 20, against its own error of $1.6\times10^{-4}$.
   - *In a small cell*, where a round is due less than a collision or two: second order at $\zeta=0.1$ in 10 particles lost 5.5% of its collisions.

   The four additions of Section 3 mend both, and the checks of Section 8 hold them to it: one step of Maxwell molecules is right to the scatter of the measurement ($6\times10^{-5}$) in cells of 4 to 300 particles that are large enough for their order, in a cell at its first step as in one that has run for long. For hard spheres and variable hard spheres the checks in small cells are that the groups hold their shares, that the collisions come to $N\zeta/2$, with a number of particles that changes from step to step, and that a gas in equilibrium stays there. Things learnt on the way, each of which a simpler version got wrong:
   - To make the draws first is not enough by itself, and is worse than the article's procedure at the longest step ($-1.8\times10^{-2}$ in 20 particles): a collision makes two particles, so a group that must end empty ends with one whenever an odd number is asked of it.
   - What is carried must be right at the first step of a cell too. A cell that begins with nothing carried is out by $7\times10^{-2}$ at its first step (third order at its longest step, 10 particles), and by 5% in what it leaves after four mean collision times. A cell now begins at a random place in each thing that it carries, which makes its first step right on average.
   - Particles that have met must be kept apart through the whole step, and not only the two of one collision: at fourth order the narrower rule left $2.8\times10^{-4}$ in 20 particles.
   - A number is made even by a collision more and a collision fewer by turns, or not at all. To do the one alone and owe the difference went wrong where it could not be paid back: second order in 3 particles made no collision at all, and reported nothing.
   - Every plan of one step is drawn from the same random numbers, which are the step's own. A plan drawn afresh after one that did not fit is a choice among plans, and the numbers of a plan thrown away must not come up again in the collisions.

   **A cell can be too small for its order.** Where the upper groups hold less than a particle between them the step cannot be made as it is meant: partners that have met are paired, an odd number is left odd, what a group is owed is more than a cell carries, or a collision is not made. The step counts each in its report, and a cell is large enough where all four counts stay at nothing. At the longest step of the order that is so from 4 particles for the second order, 8 for the third, 36 for the fourth, about 275 for the fifth and about 1500 for the sixth (nothing counted in a million steps or more; in 400 000 for the sixth); inside the longest step it takes more (third order at half its longest step: 12). Measured on one step at the longest step of the order, in a cell kept and in a new one:

   | Order, particles | Counted in a step | Out by |
   |---|---|---|
   | 2, in 4 and more | nothing | nothing seen ($\pm6\times10^{-5}$) |
   | 2, in 3 | an odd number left odd, 0.3 to 0.7 | 0.1; a third too many collisions, or too few |
   | 2, in 2 | a collision not made, 0.2 to 0.4 | 0.28; no collision is made |
   | 3, in 8 and more | nothing | nothing seen ($\pm7\times10^{-5}$) |
   | 3, in 7 | partners that had met, 0.007 | $6\times10^{-4}$ |
   | 3, in 4 to 6 | all four, 0.02 to 0.2 | $2\times10^{-3}$ to $2\times10^{-2}$ |
   | 4, in 36 and more | nothing | nothing seen ($\pm6\times10^{-5}$) |
   | 4, in 20 to 30 | partners that had met, 0.003 to 0.008 | $1\times10^{-4}$ at the most |
   | 4, in 8 to 10 | partners 0.01, odd numbers 0.01 to 0.02 | $2\times10^{-4}$ to $1\times10^{-3}$ |
   | 5, in 275 and more | nothing | nothing seen ($\pm6\times10^{-5}$) |
   | 5, in 100 | partners that had met, 0.001 | $1\times10^{-4}$ at the most |
   | 6, in 1500 | nothing | nothing seen ($\pm6\times10^{-5}$) |
   | 6, in 300 | partners that had met, 0.0003 | nothing seen ($\pm6\times10^{-5}$) |

   So the counts are a strict test: a few in a thousand steps do no harm that can be measured, and a few in a hundred do. They are to be added up over a run, for a cell too small may take hundreds of steps to its first count. At a short step the upper groups are nearly empty in a cell of any size, and fourth order at a tenth of its longest step still counts a pair that had met now and then in 500 particles, with no error to be seen. The exact weights of Test 14 have many groups and are never without counts: twenty groups at $\zeta=0.5$ leave an odd number odd once in 70 steps even in 1000 particles. A cell kept is right all the same, to the $1\times10^{-4}$ that was looked for, but a new cell is out at its first step: by $8\times10^{-4}$ in 20 particles and $5\times10^{-4}$ in 50 at $\zeta=0.5$, and by $2\times10^{-3}$ at $\zeta=1$ in 50 particles and at $\zeta=3$ in 1000. With five groups and 300 particles nothing is counted and nothing is out.

   **The step does not refuse a small cell. It counts, and the run is judged.** A fixed least number of particles would be the wrong rule three times over: the number changes with the step as well as with the order, a cell that counts something now and then is still right to all that can be measured (sixth order in 300 particles), and in a flow one thin cell would stop a whole run. So there are two checks, both in the solver (`tally`). Before a run, a warning if the cells hold fewer particles than the order has room in at its longest step. After it, the tally: all that was counted, as a share of the collisions. Measured at the longest step of each order:

   | Order, particles | Counted in a thousand collisions | One step is out by |
   |---|---|---|
   | 6, in 300 | 0.009 | nothing seen |
   | 5, in 100 | 0.07 | $1\times10^{-4}$ at the most |
   | 4, in 30 | 0.5 | $1\times10^{-4}$ at the most |
   | 4, in 20 | 2 | $1\times10^{-4}$ at the most |
   | 3, in 7 | 4 | $6\times10^{-4}$ |
   | 4, in 8 to 10 | 11 to 24 | $2\times10^{-4}$ to $1\times10^{-3}$ |
   | 2, in 3 | 500 to 1000 | 0.1 |

   A run passes with one in a thousand or less. The line is on the safe side: nothing below it was found to be out by more than a part in ten thousand, and a run just above it may be right all the same. The exact weights at a long step in small cells are above it (twenty groups at $\zeta=0.5$: 9 in a thousand in 20 particles, 3 in 50, 0.06 in 1000; 270 groups at $\zeta=3$: 3 in a thousand in 1000 particles, 0.25 in 5000), so Test 14 is to use cells of thousands.

   **A cell whose steps repeat can fall in step.** What a cell carries is not random. Where its number of particles, or its collision fraction, goes through the same few values over and over, it can come to round the same way at every step of a kind: with 10 and 500 particles by turns, second order at its longest step made a tenth too few collisions at each step of 10 and made them up at the steps of 500, and third order 1.7% too few. Nothing is counted. Over many cells it averages out, since each begins at random, and a number of particles that changes at random shows nothing of it. No test of Section 7 has such a cell, but a solver that takes steps of two lengths by turns would. It is left as it is for now. A random nudge in the rounding would mend it, at the cost of some noise in every cell and of measuring the fewest particles of each order again. It was looked for in the first flow (step 5 of Section 10): the cells sorted by their number of particles, and the collisions they made against the collisions they were due. **It does not show there.** In a gas between periodic ends, over 1.5 million steps of 40 cells, every size of cell made what it was due: to 0.02% in cells of 20 particles on average and to 0.005% in cells of 100, for the second and the third order, with nothing beyond the scatter (the worst size of each run 1.3 to 2.8 of its own errors, among 19 to 35 sizes). So it is left as it is, and a shorter run of the same kind is one of the checks of Section 8.

   Apart from this, a small cell does not relax as a large one does, whatever the scheme, because a collision keeps the momentum of its cell. Take the anisotropy of the gas over all its particles, about the mean velocity of the gas. The part of it that lies in the mean velocities of the cells does not relax at all: $1/N$ of it, for particles that come into their cells at random. The rest relaxes a little faster than in a large cell: a pair leaves $1-1/(N-1)$ of it on average, where a pair of a large cell leaves $1-1/N$. For Maxwell molecules and pairs taken one after another that is exact, in a cell of any size, and it is one of the checks on Bird's scheme (Section 8). At $t=4$ the two together leave $1/N+(1-1/N)\,(1-1/(N-1))^{2N}$ of the anisotropy: 0.185 in cells of 10 particles, 0.159 in 20 and 0.145 in 50, against 0.135 in a large cell, and the first order at a short step was measured to leave just that. (An earlier version of this plan put it down to partners that meet again. The numbers were right and the reason was not.) The high orders are slower again by a little. At $\zeta=0.1$ the second order leaves 0.189, 0.164 and 0.147, and the third and fourth the same to within the scatter of 0.0003; third order at its longest step leaves 0.184, 0.161 and 0.146. Against the exact answer of the small cell that is 0.004 more in 10 and in 20 particles and 0.002 in 50: a fifth of what the small cell costs any scheme in 20 and in 50, and less in 10. Both are a matter of the number of particles and not of the step, both go as $1/N$, and they set how many particles a cell of the tests in space needs.

   A cell keeps a few numbers from one step to the next, which the article's procedure does not.
2. **H-DSMC for a mixture.** Derived, built and checked (Section 3, the method for a mixture; Section 8); Tests 7, 12 and 13 are run with it. The derivation is settled and the rest is open, for the author:
   - *The derivation is in the article.* It was published on 2026-12-12, as part of Section 3.3 and with the numbers (35) to (39): the collision equation of each gas, the levelled bounds, the mixture as one gas, the collision of two unlike molecules, and the decay of the drift. It stands in Section 3.3 and not in Section 2 so that Eq. (34), which this plan, the code and the result files cite, keeps its number.
   - *The bounds are levelled.* The groups need one rate of collision for every gas of a cell, and the derivation gets it by giving the gases that collide less often dummy collisions among their own particles. The cost is small in a mixture of like shares (2.5% of the collisions of helium in equal parts) and large in a cell that is nearly all one gas: a few atoms of helium in argon set the rate of the cell at $\kappa_{12}n$, 1.39 times the rate of the argon, and 28% of the pairs of the argon are then dummy ones. Bird's scheme has none of that. No way was found to keep the groups without one rate.
   - *The cost is counted alike in every method.* The baselines first took the largest bound of the cell for every pair and counted every pair drawn, which made H-DSMC look cheaper by 9 to 14% for a reason that was not the method. They now select a pair in proportion to the bound of its two gases, as H-DSMC does, and count the pairs selected (Section 3). Nothing that they measure changed by a digit, since the same pairs collide. Counted so, H-DSMC selects more pairs than Bird's scheme in every mixture, by its levelling: 1.2% in equal parts, 12% in the tube of Test 13 and 15% in the fast cylinder of Test 12, and it takes 3 to 14% more processor time in those flows (Section 7, what a mixture costs each method).
   - *How argon and helium collide.* The article names the two gases and does not say. The tests take Maxwell molecules that scatter evenly, with the three collision rates in the ratios that variable hard spheres have at 200 K (Section 7, Tests 7, 12 and 13 as built): for them the decay of the drift, the diffusion coefficient and the viscosity of the mixture are exact, which is what the tests are held against. With variable hard spheres the decay of the drift is not one exponential and the diffusion coefficient is known only as a series, as the viscosity of Test 5 is for hard spheres. The collision step takes any model of a pair (`Mixture`), and a check runs it with hard spheres; the tests were not run with them.
3. **The number density of a cell among many.** Settled: one particle fewer, $N-1$. The collision fraction of a cell is set from its number density, and with the particles that the cell holds at that step the pairs go as $N^2$. In one cell of a fixed $N$ that is the article's $N\zeta/2$. In a domain where $N$ scatters from step to step, the mean of $N^2$ is above the square of the mean, and the collision rate comes out too high by a share $1/N$. Three rules were built and measured (`Density` in the solver), in a gas between periodic ends, as the pairs selected over those of one large cell:

   | Particles in a cell | Those of the step, $N$ | One fewer, $N-1$ | A mean over 100 steps |
   |---|---|---|---|
   | 5 | 1.198 | 0.9986 | 1.0067 |
   | 10 | 1.100 | 0.9995 | 1.0067 |
   | 20 | 1.050 | 0.9997 | 1.0033 |
   | 50 | 1.020 | 0.9999 | 1.0014 |

   Bird's scheme and the second order agree on every number of the table. In a sheared gas of 20 particles a cell the first rule gave a viscosity 5% too low, as the table says it must, and the other two the viscosity of the theory within the 1 to 2% of that run.

   - **$N-1$ is exact and has no memory.** A molecule collides with the others of its cell and not with itself, so the pairs go as $N(N-1)$, whose mean is the square of the mean. It is right at the first step of a cell and in a flow that changes.
   - **A mean over time lags.** It is the least noisy of the three, but in the first steady flow that was run with it, the beam of Test 8, the gas near the wall is heated and thinned by the beam, and the mean of 200 steps had not followed: every method came out below its own prediction, by 3.5 of its errors on average and 9 at the worst. With $N-1$ the same runs are within 1.1 on average.
   - **The price of $N-1$ is that the collision fraction of a cell scatters with its particles**, by $1/\sqrt N$, and a method can only take a step that its fullest cell can take. So in a flow:
     - The collision fraction that a test names is that of the mean number density.
     - A method is run at a step only if its longest step is 1.2 times that or more. The third order, whose longest step is 0.5, is not run at $\zeta=0.5$ in a flow, and the result says so. This is the rule of Section 9 at work: a cell above the longest step is refused, and the step is neither cut short nor split.
     - The cells of the flows are large, 500 to 2000 particles, so that 1.2 is room enough. A run that is refused all the same, by one cell at one step, is left out of the result with a note that names the cell.
     - **Test 11 is the exception.** Its gas is followed along two axes, in 14 400 cells of 42 particles, and with $N-1$ the collision fraction of a cell scatters by a sixth: no step is short enough for the fullest cell of a long run. It has the mean of the cell over its last 200 steps, for every method. The flow changes in thousands of steps, so the mean follows it.

   **Hard spheres in a flow have one bound for all cells and all steps**: the cross-section times 8 thermal speeds of the hottest wall. A bound found again from the particles of each cell at each step would make the time step differ from cell to cell. With the fixed bound a step of the collision fraction $\zeta$ is some 0.27 $\zeta$ mean collision times long, where for Maxwell molecules it is $\zeta$, and nearly three quarters of the pairs selected are dummy collisions. So at the three steps of every comparison a method is asked much less of with hard spheres than with Maxwell molecules, and the two gases are not to be set side by side at one $\zeta$.
4. **Kuhlthau's data.** Open. Test 9 needs the measured torques from the original report (A.R. Kuhlthau, "Recent low density experiments using rotating cylinder techniques", Proc. First Int. Symp. on Rarefied Gas Dynamics, 1960), and the temperature of the experiment, which the test takes as 293 K. They were not found on the web. The result of Test 9 gives what is needed to set them beside it: the turns a second and the torque in newton metres on the whole length of the cylinders, for each speed. Two things stand between the gas of the test and air: its Prandtl number is 0.67 where that of air is 0.71, since its molecules do not rotate, and the test has no ends where the cylinders of the experiment were three gaps long.
5. **The size of Test 12.** Run scaled down in size; open is whether the article is to say so, or the test to be run larger. The cylinder of the article has a radius of a metre at 2.76 Pa, a thousand mean free paths of the argon, and its wall moves at 1000 m/s, 3.6 thermal speeds of a molecule of the mean mass. At that speed the argon ends $e^{12}$, 160 000 times, denser at the wall than at the axis. At that size a run is some 40 000 mean collision times in a thousand shells or more. The test is run twice (Section 7). *At one thermal speed, with a radius of 50*: the argon is 2.5 times denser at the wall, a run takes 800 mean collision times, and the two times can be held against what the viscosity and the diffusion coefficient of each method predict. *At the speed of the article's wall, with a radius of 20*: the separation that the article is to show, the argon in a layer at the wall, held against the exact final state. What is scaled down there is the size alone: 17 mean free paths of the argon as filled, where the article's cylinder has a thousand. The layer of argon is $R/24$ thick at this speed, whatever the size, so a larger cylinder needs more shells in proportion (160 for the radius 20), and its run goes as the square of its radius. The radius, the speed and the shells are asked for by the request.
6. **Hardware for Test 15.** Run on a laptop of ten processors, four fast and six slow, which is what there was. Open: whether it is run again on a machine of many like processors, or on a graphics processor, and on which. What the laptop suggests is that H-DSMC would gain more there than Bird's scheme in batches, since less of its step is done by one processor (Section 7, what the runs of step 8 do not show). That is a guess from the parts of a step and not a measurement, and it holds for one large cell alone: a flow shares out its cells in any scheme. **Run on a graphics processor, as step 12** (Section 7, what step 12 shows): on an H100 the guess holds, by more than was guessed, 2.8 to 3.0 times in one cell of a hundred million particles and more, and there is a lead in many cells too, of 1.4 to 2.0 times. Still open: a processor of many like cores, and more cards than one.
7. **Licence.** None is chosen yet.
8. **The fourth quantity of Test 4.** Settled: both, each where it can be shown (the last paragraph of this item). The article puts the filling of the tail on the map of the error at the rate 1/6, the slowest of the four, and says that the error is smaller still there. Two things stand against that.

   **The tail does not relax at one rate, and Eq. (34) is not its error.** The parameter $K$ of the BKW solution goes to 1 as $e^{-t/6}$, but the share of the particles beyond 3.5 thermal speeds is not $K$: it starts at about a seventh of the collision rate and ends at a third. A step of order $m$ gives the series of the exact solution in the step up to $\zeta^m$, which is computed (`Bkw::share_beyond_by_order`). Its error, as a share of the way from the start to equilibrium, is that of Eq. (34) at a rate of 0.19 for the first order, 0.32 for the second and 0.25 for the third: no one point on the axis of the map. For the second order the tail is as exposed as the heat flux, not less.

   | One step of $\zeta=0.5$ | Order 1 | Order 2 | Order 3 |
   |---|---|---|---|
   | Error in the tail | $4.0\times10^{-3}$ | $6.7\times10^{-4}$ | $4.6\times10^{-6}$ |
   | Eq. (34) at $\nu=1/6$ | $3.5\times10^{-3}$ | $9.6\times10^{-5}$ | $2.0\times10^{-6}$ |
   | Eq. (34) at $\nu=1/3$ | $1.4\times10^{-2}$ | $7.7\times10^{-4}$ | $3.2\times10^{-5}$ |

   **A browser cannot measure it.** One step of a tenth adds four fast particles to a cell of 50 000, and the error of Nanbu's scheme in it is a twentieth of a particle, under a scatter of two. To see that error at five times its scatter takes some 50 000 runs; at a step of a half, some 500. In 400 runs of 20 000 particles the measured errors agree with the series and none stands clear of zero.

   The fourth moment of the same gas relaxes at one rate, 1/3, is measured in a second and lies on Eq. (34) for every method.

   **Decided: the fourth moment goes on the map, and the tail is kept beside it.**

   - *The map*, run in the reader's browser, has the beam, the stress, the heat flux and the fourth moment, at the rates 1, 1/2, 1/3 and 1/3. All four lie on Eq. (34) for every method and step.
   - *The tail* is a result of its own beside the map, from runs made ahead of time with the command line runner of step 5, against its own line from the series of the exact solution and not against Eq. (34). Only the errors that can be measured are shown. By the scatter measured so far, in runs of 50 000 particles, these are Nanbu's scheme at every step (some 500 runs at $\zeta=0.5$, some 80 000 at $\zeta=0.1$) and the second order at $\zeta=0.5$ (some 20 000 runs). The second order at $\zeta=0.1$ and the third order at any step would take a hundred million runs or more, and are given by the series alone.

     **The runs are made**, with the command line runner, several at once (`results/test-4-tail-*.json`). The error is that of one step in the fast particles, as a share of the way from the start to equilibrium:

     | Method, step | Runs | Error in the tail | Its scatter | The series says | Clear of zero by |
     |---|---|---|---|---|---|
     | Nanbu's scheme, 0.5 | 600 | $5.9\times10^{-3}$ | $1.0\times10^{-3}$ | $4.0\times10^{-3}$ | 5.6 errors |
     | Nanbu's scheme, 0.3 | 4000 | $1.3\times10^{-3}$ | $3.1\times10^{-4}$ | $1.5\times10^{-3}$ | 4.3 errors |
     | Nanbu's scheme, 0.1 | 100 000 | $1.6\times10^{-4}$ | $3.6\times10^{-5}$ | $1.8\times10^{-4}$ | 4.4 errors |
     | Second order, 0.5 | 40 000 | $-7.9\times10^{-4}$ | $1.2\times10^{-4}$ | $-6.7\times10^{-4}$ | 6.6 errors |

     Each stands clear of zero and lies on the series of the exact solution, within 1.8 of its errors. Nanbu's scheme adds too few fast particles and the second order too many, as the series says. The first estimates of the runs were short by a fifth to a half, and the numbers of the table are what it took. A result of Test 4 now says in its notes for which methods the error of the tail stands clear, by four of its own errors in a hundred runs or more; the runs of a page show it for none.
   - *The article* is to change with it: the map of Test 4 loses its point at 1/6, the card names the fourth moment as the fourth quantity, and the sentence that the error is smaller still in the tail gives way to one that says the tail does not relax at one rate and is, for the second order, about as exposed as the heat flux.

   The code gives all five quantities in one result, and a page draws the four of the map by their names.
9. **The beams of Tests 1 and 2 are thin, not infinitely thin.** Built as Section 7 has it; what is open is whether the article says so. In Test 1 the beam is a tenth of the gas and its particles differ by a millionth of the thermal speed. In Test 2 it is 2% of the gas, and $\tau_b$ is taken for the density of the rest. The beam also heats the gas that it is scattered in, which the closed form does not have: 2% of the particles at four thermal speeds carry a tenth of the energy of the gas. The warmer gas meets the beam a little more often, so the beam dies out faster than the closed form says, for every method alike. Measured with Bird's scheme, which has no error of the time step here, in 3000 runs of 50 000 particles:
10. **The gas of Test 11.** Built with a gas twice as dense as that of Test 9; what is open is whether that is the test the article means. Its card has the cylinders of Test 9 with the inner one turning faster. At 13.3 Pa that gives no vortices at any speed (Section 7, Tests 9 and 11 as built): the gap is 32 mean free paths wide, and vortices need a Reynolds number of 95, which a gas so thin reaches only at speeds where its own heating takes it away again. Riechelmann and Nanbu, whom the card names, changed the density of the gas at one speed and not the speed. The choices are a denser gas, as built (26.6 Pa, vortices above 1.63 thermal speeds, 1500 turns a second), or one denser still (40 Pa, above 1.05 thermal speeds, at five times the work), and in either case the card of the article is to say so.

   | Beam, as a share of the gas | Below $e^{-t/\tau_b}$ at $t=1.2\,\tau_b$ | at $t=1.9\,\tau_b$ |
   |---|---|---|
   | 2% | 0.4% of the share (0.0013) | 0.75% (0.0011) |
   | 10% | 2% (0.006) | 4.5% (0.006) |

   It goes as the share of the beam. At 2% it is a fifth of the scatter of the eight runs that a page makes, half the error of the second order at $\zeta=0.5$, and far above that of the third. So the test as a page runs it shows Nanbu's scheme against the others, which is what the article asks of it; a run that is to tell the second order from the third needs a beam of a few parts in a thousand, and the particles for it. The other choice is to measure every method against Bird's scheme at a very short step in the same cell, and not against the closed form.
11. **Which time relaxed method is meant** (step 9). Built and run; what is open is the paper of 2001. The exact weights alone are H-DSMC with another table of probabilities: they keep every group up to a cut and replace nothing, and they are Test 16. The method of Pareschi and Russo replaces the high terms of the Wild sum by a gas in equilibrium, and it is Test 17, as the orders 1 to 3.
    - *Which form.* The scheme with the weights $(1-\tau)\tau^k$ and $\tau^{m+1}$, which its authors call the simplest possible choice, made by the sharing out and the collisions of Trazzi, Pareschi and Wennberg (SIAM J. Sci. Comput. 31, 1379, 2009, Algorithms 4.2 and 4.3) and checked against Pareschi's lecture of 2010. The paper of 2001 (SIAM J. Sci. Comput. 23, 1253) could not be opened. Open, for the author, who may have it: whether it has other weights, and whether the three things that are this code's (Section 7, Tests 16 and 17 as built) are as that paper has them.
    - *The recursive form* of the paper of 2009, which is said to have no error of the time step in one cell, is not built. It is another scheme: every term of the Wild sum made by collisions, as the exact weights of H-DSMC are, and Test 17 has those in one cell, with no error at any step up to five mean collision times.
    - *At the same step, with the cost counted.* Every method is run at the same steps, and the result has what each cost: the pairs put to the acceptance test and the particles replaced, for each particle in a mean collision time. A comparison at the same cost alone cannot be made: at the steps where the costs are near the time relaxed method is the farther off, and where it is cheap no order of H-DSMC takes the step.
    - *What the particles replaced keep* (Section 7) is of any scheme that replaces particles and keeps the momentum of a cell exactly. Open: whether the article says it. It is not in the two texts that were read, which say only that the scheme is exactly conservative with a suitable draw.
    - *The cells of Test 16.* The exact weights at a long step count more than one in a thousand in small cells (item 1): the long steps are run with 2000 particles in a cell, a step of $\zeta=4$ in variable hard spheres is not run, and in the cells of Test 11 they are above the line at $\zeta=0.3$ already.
12. **The bound of step 10.** Settled, but for what is not proved. *The measure*: the whole distribution, in total variation, for any gas whose collision rate has a bound; and for Maxwell molecules the quantities that a flow feels the step through (the stress, the heat flux, every moment), where the bound is tight. *The gases*: any with a bound of its rate, for one step and for a fixed time; Maxwell molecules for the sharper statements. *Where*: in a note of this repository, [error-bound.md](error-bound.md), which Test 18 checks. Whether the article is to have it, whole or as a sentence with its constants, is for the author. *Not proved*, and the note says so: that many steps of a cell of $N$ particles stay within a constant over $N$ of the scheme. The runs of Test 18 show it to parts in $10^5$ in cells of 100 000 particles and more, and Babovsky and Illner proved it for the first order. Five of the papers that the note names could not be opened and are taken from later texts (the note says which, and what is taken from each); the theorems for any gas use nothing that is not in the article.
13. **Whether H-DSMC carries over to charged particles** (step 11). Settled: it does, as a scheme, and it is not nearer the plasma for it ([charged-particles.md](charged-particles.md); Section 7, what step 11 shows). What Test 19 is held against is a number made by runs, since the rate of the textbooks is that of a gas that keeps two temperatures and no other shape. The baseline that stands for Nanbu's is Nanbu's scheme of this workspace at a collision fraction of one, with the angle of Nanbu or of Takizuka and Abe. Of the papers that the step names, the three first ones (Takizuka and Abe, Nanbu, Bobylev and Nanbu) could not be opened: their formulas are taken from four later papers that write them out and that were read in full, and the note says which. Open, for the author: whether electrons and ions are to be run, which would take a law of the angle for the first harmonic beside the one for the second; and whether the one angle made for the stress, which with every particle in one pair is far nearer the plasma than the angles of Takizuka and Abe and of Nanbu in this test, is worth a look of its own. It is not H-DSMC, it was found on the way, it is shown for the stress of one start alone, and it was not found in the papers read, which is not to say that it is new.
14. **What the article claims.** Steps 5 to 7 do not show H-DSMC nearer than Bird's scheme in any flow, of one gas or of a mixture (Section 10, beyond the article; Section 7, what step 7 shows), and step 9 does not show it at any longer step: with every term kept, the groups of H-DSMC give what Bird's scheme gives. To decide, by the author: whether the article says so, and what it puts forward in its place: the ladder and the formula for the error of a flow, which the tests confirm, and whichever of steps 8 to 11 holds. Step 8 holds in part: the collisions of a round are made at once, but so can those of Bird's scheme be, in batches, and the two are then close (item 15). Step 9 holds against the time relaxed method and not against Bird's scheme: at the same step, and at a cost that is near, H-DSMC is nearer than the time relaxed method of the same order, by far from a quarter of a mean collision time on, which the article can say of its nearest relative (Section 7, what step 9 shows). Step 10 holds: that the collision step is of the order $m$ is proved, with its constants, for any gas whose collision rate has a bound, which the article can state as a theorem where it now shows it by its tests (Section 7, what step 10 shows). It is a statement of the collision step alone, and takes nothing from the finding above: Bird's scheme has no error of that step at all. Step 11 does not hold: among charged particles, where the schemes in use pair every particle once as Nanbu's does, H-DSMC is not nearer than they are, because their error is that of the one partner and not that of the step (Section 7, what step 11 shows). So of the steps beyond the article, step 9 alone finds a scheme that H-DSMC is nearer than, the time relaxed method; none finds it nearer than Bird's scheme, or here than the schemes of plasma physics. What they find is where the method stands, and why.
15. **What the card of Test 15 says of Bird's scheme.** Open, for the author. The card has Bird's pairs made one after another, "because a later pair may hold a particle of an earlier one", and says that if the method has an advantage over Bird's, it is this one. The first is so of Bird's scheme as it is written and not of what it can do: three in four of its pairs at $\zeta=0.3$ hold no particle of an earlier pair, and its pairs fall into 9 batches that are made at once (Section 7, what the runs of step 8 show). So the test as built holds H-DSMC against both. To decide: whether the card names both, and what it says of the result, which on a laptop is 2.6 to 3.1 times the speed of Bird's scheme on one processor, and 7 to 40% over Bird's scheme on the same processors in one cell of 4 to 10 million particles. Also open here: whether Bird's scheme in batches is taken further before anything is claimed (a sorting that many processors share, which the first try did not make faster), since the comparison is only as fair as that scheme is fast. Step 12 gives the card a second number: on a graphics processor, where the batches are found by claims and in the fastest of six ways, H-DSMC is 2.3 to 3.0 times as fast as Bird's scheme in batches from ten million particles on, and Bird's scheme with its pairs one after another in one cell is a thousand times slower than either.

## 12. Out of scope

- Chemistry, internal energy of molecules, ionisation, and dense-gas effects. The plasma of step 11 is charged particles that deflect one another and nothing more: no fields, no ionisation, one cell.
- Complex geometry and unstructured grids. The domains of Section 6 are all that the tests need.
- A general-purpose DSMC code. This solver is for H-DSMC: for the fifteen tests first, run well and made reproducible, and then for what is added to the method (Section 10, steps 9 to 11).
