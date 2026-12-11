# Build plan

This file says what this repository is to hold, in enough detail to build it without any other context. Section 10 marks what is built so far.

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

## 4. The method and what it is compared with

Every test compares the same five lines: a reference, Bird's DSMC, Nanbu's scheme, and H-DSMC of the second and third order. They are not equals in the code. H-DSMC is the solver's own collision step, and the others are there to be compared with it. Section 9 says how the code keeps them apart.

**The solver's own method**

1. **H-DSMC of order $m$**, as in Section 3 above. The tests use $m=2$ and $m=3$; the code must take any order, and the article's figures go to $m=5$.
2. **The exact weights**, for Test 14 only: the same groups sampled with $e^{-\zeta}(1-e^{-\zeta})^j$, Eq. (24), cut off at a high group. These are the weights of the time relaxed methods and take any $\zeta$. This is the H-DSMC step with another table of probabilities, and not another scheme. The cut has to be set from the longest step to be taken, for what is above it is lumped into the last group: to lose no more than a millionth of the particles takes 20 groups at $\zeta=0.73$ and 270 at $\zeta=3$.

**The baselines**

3. **Nanbu's scheme**, Eq. (7), in Babovsky's form: $N\zeta/2$ pairs chosen without replacement, so a particle collides at most once in a step. It is H-DSMC of order 1 and needs $\zeta\le1$. It is written a second time, on its own, so that it checks the H-DSMC step at order 1 and does not lean on it.
4. **Bird's DSMC**, the no time counter scheme: $N\zeta/2$ pairs picked one after another from all the particles of the cell, with replacement, so a particle may collide again within the step. It takes any $\zeta$.

**The yardstick**

5. **The reference**: the exact answer where a test has one, and otherwise a run at a step so short that the method no longer matters.

All of them use the same acceptance test, $\alpha<\sigma_T c_r/(\sigma_T c_r)_{max}$ with $\alpha$ uniform in $[0,1)$, the same collision models and the same bound. $N\zeta/2$ is seldom a whole number: in both baselines the part of a pair that is left over is carried to the next step of the cell, as Bird's programs do, and a cell begins with a random part of a pair, so that its first step is right on average too.

## 5. Gas models

| Model | Used by | Notes |
|---|---|---|
| Maxwell molecules, isotropic scattering | Tests 1, 3 to 6, 8, 10, 14, 15 | The collision rate does not depend on the relative speed: $\mu$ is exact and no pair is turned down. A collision keeps the velocity of the centre of mass and turns the relative velocity to a direction uniform on the sphere. |
| Hard spheres | Tests 2, 5, 6 | Rate proportional to the relative speed: needs the bound and dummy collisions. |
| Variable hard spheres | Tests 9, 11 | The model of the paper: $\sigma_T=\sigma_{ref}\,(c_{ref}/c_r)^{2\omega-1}$, with $\omega$ the exponent of the temperature in the viscosity, between 1/2 (hard spheres) and 1 (Maxwell molecules). Setting $\sigma_{ref}$ and $c_{ref}$ from a diameter at a reference temperature is left for Tests 9 and 11, where the viscosity checks it. |
| Argon and helium, a mixture | Tests 7, 12, 13 | Needs H-DSMC for more than one gas, each pair of gases with its own bound of the collision rate. **This version of the method is not derived yet** (see Section 11). |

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

**The tests of a flow**

- Test 8, with 48 runs: every point of every curve is within 4.5 of its own errors of what the step of its method is to give. At $\zeta=0.5$, two mean free paths of the beam into the gas, Bird's scheme keeps the law, Nanbu's has lost more than half of the beam that should arrive, and the second order lets 13% too much through.
- Test 5, in a narrow gap: the gas of Nanbu's scheme at $\zeta=0.5$ is $1-\zeta/4$ as viscous as that of Bird's, in the sheared gas and in the shear wave, and the gas slips at the walls by some 1.8 mean free paths.
- Test 6: the gas of Nanbu's scheme at $\zeta=0.5$ conducts $1-\zeta/6$ as well as that of Bird's, and at $\zeta=0.6$ its Prandtl number is $0.85/0.9$ of 2/3.
- Test 10: with both splittings the wall has given the gas the momentum of the closed form to 2%, the gas at the wall slips, and the gas far from it is at rest.
- Test 10: the run at a very short step is a little below the closed form, and Nanbu's scheme at $\zeta=0.5$ is below that run by the 4 to 6.5% that its viscosity costs, within the scatter.
- The same request gives the same flow, whether its runs are made one at a time or ten at once, and another seed gives another.
- The runner takes a request by its parts, writes the result to a file, warns of cells too few in particles for an order, and refuses what it cannot read.
- A flow that cannot be run is refused with the reason. A method that has no room at a step is left out with a note, and so is one that a cell refused in the middle of a run.
- The kernel in a browser gives Test 8 to the last digit as a laptop does.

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
2. **The baselines**: Bird's scheme and Nanbu's, in a part of their own. They fill the same slot in the solver as the H-DSMC step (in: one cell, its particles, the gas model, the step and the random numbers; out: the cell after its collisions), so that a test names its collision step and nothing else changes. The core does not know the baselines. They depend on it and never the other way round, and the core builds and runs without them. They get what the comparisons need and no more. Built, in `crates/baselines`: the collision step is written there a second time, down to the collision of one pair, and takes from the core only the gas models, the random numbers and the slot.
3. **Domains and boundaries** of Section 6, with both splittings. These belong to the core. Built: the gas between two planes (Section 6). The two domains between cylinders come with step 6.
4. **A browser build** of the core and the baselines, for the tests that the article runs live in the reader's browser: Tests 1 to 4, 8 and 14. These must run in about a second on a phone, with some $10^4$ to $10^5$ particles. Built for the tests of one cell, in three parts. `crates/tests` holds the tests: a request in, a result out, both as JSON, and the same on every platform. `crates/browser` is the kernel: it compiles the tests to WebAssembly (370 KB) and passes the two texts across the border with the page, and adds nothing. `web/` is the TypeScript: the types of a request and a result, a loader for the kernel, a worker that holds it, and a client that a page calls (`new Hdsmc({ kernel }).run({ test: 1 })`). With the sizes of Section 7 the five tests take 0.25 to 0.4 s each in Chromium on a laptop with an Apple processor; they have not been timed on a phone. Test 8 is the sixth: as it stands (6000 particles in 8 cells, 4 runs, at $\zeta$ = 0.3 and 0.5) it takes 0.8 s in Node on the same laptop. The kernel holds the other tests of a flow too, and says of each test whether it is sized for a page (`browser`); a page lists those.
5. **A command line runner** for the tests that are run ahead of time: Tests 5 to 7, 9 to 13 and 15. One command for each test, with the method, the step and the seeds as arguments. Before a run it warns if the cells hold fewer particles on average than the order has room in. It does not refuse them: the number holds at the longest step only, and the tally of the run is the judge. Built, as the program of `crates/tests`: `hdsmc-tests 5 --gas hard-spheres --methods bird,hdsmc-2 --steps 0.1,0.3 --seed 7 --runs 16 --out file.json`. Every number of a request can be set by its name. The runs of a test are spread over the processors of the machine, and the result does not depend on how many there are.
6. **Results as data.** Each run writes one JSON file with the test, the method, $\zeta$, the seeds, every parameter, the version of the code, and the measured quantities with their mean and spread. With them goes the tally of the run: what its collision steps counted, and how much of it in a thousand collisions. A run that counted more than one in a thousand had cells too small for its order, and its test fails. The article draws its figures from these files and never from numbers typed by hand. The files of the tests run ahead of time are in `results/`, with the script that makes them again (`results/make.sh`).
7. **Tests of the code itself**: the checks of Section 8, run on every change.

The fifteen tests sit on top of all of this, and are the only part that knows both the core and the baselines.

**Language.** The core, the baselines, the tests and the runner are written in Rust, compiled natively for the long runs and to WebAssembly for the browser, so that one kernel serves both and the parallel step of Test 15 has real threads. TypeScript is the layer between the WebAssembly build and the page: it loads the kernel, runs a test off the main thread, and hands the article its results with their types. No physics is written in TypeScript.

## 10. Order of work

1. The probabilities, the counts and the checks on them (no particles yet). **Done.**
2. H-DSMC in full, for one gas in one cell, and nothing beside it: the rounds of any order, the three collision models of one gas, the bound and the dummy collisions, and random numbers that are the same on every platform. Its own one-cell checks of Section 8, and a review of the code against Sections 2.5 to 2.8 of the article. **Done.**
3. The two baselines beside it, and the checks of Section 8 that are theirs. **Done.**
4. The browser build, and Tests 1 to 4 and 14. This is part 3.1 and 3.2 of the article. **Done.**
5. One dimension between two planes, walls, both splittings; Tests 5, 6, 8 and 10. With the command line runner come the long runs of the tail of Test 4 (Section 11, item 8). **Done.**
6. The radial and the axisymmetric domains; Tests 9 and 11.
7. H-DSMC for a mixture, derived and checked first (Section 11); Tests 7, 12 and 13.
8. The parallel collision step; Test 15.

Each step ends with its results as data files and its checks passing.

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
2. **H-DSMC for a mixture.** The article derives the method for one gas. For Tests 7, 12 and 13 the derivation has to be carried through for several gases, with a bound of the collision rate for each pair, and checked as the single-gas method was: the probabilities add up to one, the method reduces to the single-gas one when the gases are alike, and the drift between two gases of Maxwell molecules decays at the exact rate. It is to be added to the article before those tests are run.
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

   **Hard spheres in a flow have one bound for all cells and all steps**: the cross-section times 8 thermal speeds of the hottest wall. A bound found again from the particles of each cell at each step would make the time step differ from cell to cell. With the fixed bound a step of the collision fraction $\zeta$ is some 0.27 $\zeta$ mean collision times long, where for Maxwell molecules it is $\zeta$, and nearly three quarters of the pairs selected are dummy collisions. So at the three steps of every comparison a method is asked much less of with hard spheres than with Maxwell molecules, and the two gases are not to be set side by side at one $\zeta$.
4. **Kuhlthau's data.** Test 9 needs the measured torques and the gas of the experiment from the original report (A.R. Kuhlthau, "Recent low density experiments using rotating cylinder techniques", Proc. First Int. Symp. on Rarefied Gas Dynamics, 1960).
5. **The size of Test 12.** At 2.76 Pa the mean free path is of the order of millimetres and the cylinder is a metre across. Decide whether to run it at full size or scaled down, with cells no larger than a mean free path either way.
6. **Hardware for Test 15.** It needs a machine with many cores, or a GPU, and a decision on which.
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

   | Beam, as a share of the gas | Below $e^{-t/\tau_b}$ at $t=1.2\,\tau_b$ | at $t=1.9\,\tau_b$ |
   |---|---|---|
   | 2% | 0.4% of the share (0.0013) | 0.75% (0.0011) |
   | 10% | 2% (0.006) | 4.5% (0.006) |

   It goes as the share of the beam. At 2% it is a fifth of the scatter of the eight runs that a page makes, half the error of the second order at $\zeta=0.5$, and far above that of the third. So the test as a page runs it shows Nanbu's scheme against the others, which is what the article asks of it; a run that is to tell the second order from the third needs a beam of a few parts in a thousand, and the particles for it. The other choice is to measure every method against Bird's scheme at a very short step in the same cell, and not against the closed form.

## 12. Out of scope

- Chemistry, internal energy of molecules, ionisation, and dense-gas effects.
- Complex geometry and unstructured grids. The domains of Section 6 are all that the tests need.
- A general-purpose DSMC code. This solver is for H-DSMC: for the fifteen tests first, run well and made reproducible, and then for what is added to the method.
