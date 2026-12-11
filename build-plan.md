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

**The tests of one cell**

- Each of Tests 1 to 4 and 14, run with more runs than a page has time for, agrees with what every method is to give by its order within five of its own errors, at every point of every curve, and tells Nanbu's scheme and the second order from the exact answer.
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
3. **Domains and boundaries** of Section 6, with both splittings. These belong to the core.
4. **A browser build** of the core and the baselines, for the tests that the article runs live in the reader's browser: Tests 1 to 4, 8 and 14. These must run in about a second on a phone, with some $10^4$ to $10^5$ particles. Built for the tests of one cell, in three parts. `crates/tests` holds the tests: a request in, a result out, both as JSON, and the same on every platform. `crates/browser` is the kernel: it compiles the tests to WebAssembly (370 KB) and passes the two texts across the border with the page, and adds nothing. `web/` is the TypeScript: the types of a request and a result, a loader for the kernel, a worker that holds it, and a client that a page calls (`new Hdsmc({ kernel }).run({ test: 1 })`). With the sizes of Section 7 the five tests take 0.25 to 0.4 s each in Chromium on a laptop with an Apple processor; they have not been timed on a phone. Test 8 follows with the planes, in step 5.
5. **A command line runner** for the tests that are run ahead of time: Tests 5 to 7, 9 to 13 and 15. One command for each test, with the method, the step and the seeds as arguments. Before a run it warns if the cells hold fewer particles on average than the order has room in. It does not refuse them: the number holds at the longest step only, and the tally of the run is the judge.
6. **Results as data.** Each run writes one JSON file with the test, the method, $\zeta$, the seeds, every parameter, the version of the code, and the measured quantities with their mean and spread. With them goes the tally of the run: what its collision steps counted, and how much of it in a thousand collisions. A run that counted more than one in a thousand had cells too small for its order, and its test fails. The article draws its figures from these files and never from numbers typed by hand.
7. **Tests of the code itself**: the checks of Section 8, run on every change.

The fifteen tests sit on top of all of this, and are the only part that knows both the core and the baselines.

**Language.** The core, the baselines, the tests and the runner are written in Rust, compiled natively for the long runs and to WebAssembly for the browser, so that one kernel serves both and the parallel step of Test 15 has real threads. TypeScript is the layer between the WebAssembly build and the page: it loads the kernel, runs a test off the main thread, and hands the article its results with their types. No physics is written in TypeScript.

## 10. Order of work

1. The probabilities, the counts and the checks on them (no particles yet). **Done.**
2. H-DSMC in full, for one gas in one cell, and nothing beside it: the rounds of any order, the three collision models of one gas, the bound and the dummy collisions, and random numbers that are the same on every platform. Its own one-cell checks of Section 8, and a review of the code against Sections 2.5 to 2.8 of the article. **Done.**
3. The two baselines beside it, and the checks of Section 8 that are theirs. **Done.**
4. The browser build, and Tests 1 to 4 and 14. This is part 3.1 and 3.2 of the article. **Done.**
5. One dimension between two planes, walls, both splittings; Tests 5, 6, 8 and 10. With the command line runner come the long runs of the tail of Test 4 (Section 11, item 8).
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

   **A cell whose steps repeat can fall in step.** What a cell carries is not random. Where its number of particles, or its collision fraction, goes through the same few values over and over, it can come to round the same way at every step of a kind: with 10 and 500 particles by turns, second order at its longest step made a tenth too few collisions at each step of 10 and made them up at the steps of 500, and third order 1.7% too few. Nothing is counted. Over many cells it averages out, since each begins at random, and a number of particles that changes at random shows nothing of it. No test of Section 7 has such a cell, but a solver that takes steps of two lengths by turns would. It is left as it is for now. A random nudge in the rounding would mend it, at the cost of some noise in every cell and of measuring the fewest particles of each order again. It is to be looked for in the first flow (step 5 of Section 10): the cells sorted by their number of particles, and the collisions they made against the collisions they were due. It is mended only if it shows there.

   Apart from this, a small cell does not relax as a large one does, whatever the scheme, because a collision keeps the momentum of its cell. Take the anisotropy of the gas over all its particles, about the mean velocity of the gas. The part of it that lies in the mean velocities of the cells does not relax at all: $1/N$ of it, for particles that come into their cells at random. The rest relaxes a little faster than in a large cell: a pair leaves $1-1/(N-1)$ of it on average, where a pair of a large cell leaves $1-1/N$. For Maxwell molecules and pairs taken one after another that is exact, in a cell of any size, and it is one of the checks on Bird's scheme (Section 8). At $t=4$ the two together leave $1/N+(1-1/N)\,(1-1/(N-1))^{2N}$ of the anisotropy: 0.185 in cells of 10 particles, 0.159 in 20 and 0.145 in 50, against 0.135 in a large cell, and the first order at a short step was measured to leave just that. (An earlier version of this plan put it down to partners that meet again. The numbers were right and the reason was not.) The high orders are slower again by a little. At $\zeta=0.1$ the second order leaves 0.189, 0.164 and 0.147, and the third and fourth the same to within the scatter of 0.0003; third order at its longest step leaves 0.184, 0.161 and 0.146. Against the exact answer of the small cell that is 0.004 more in 10 and in 20 particles and 0.002 in 50: a fifth of what the small cell costs any scheme in 20 and in 50, and less in 10. Both are a matter of the number of particles and not of the step, both go as $1/N$, and they set how many particles a cell of the tests in space needs.

   A cell keeps a few numbers from one step to the next, which the article's procedure does not.
2. **H-DSMC for a mixture.** The article derives the method for one gas. For Tests 7, 12 and 13 the derivation has to be carried through for several gases, with a bound of the collision rate for each pair, and checked as the single-gas method was: the probabilities add up to one, the method reduces to the single-gas one when the gases are alike, and the drift between two gases of Maxwell molecules decays at the exact rate. It is to be added to the article before those tests are run.
3. **The number density of a cell among many.** The collision fraction is set from the particles that the cell holds at that step, so the pairs go as $N^2$. In one cell of a fixed $N$ that is the article's $N\zeta/2$. In a domain where $N$ scatters from step to step, the mean of $N^2$ is above the square of the mean, and the collision rate comes out too high by a share $1/N$: 5% at 20 particles a cell. The usual cures are $N(N-1)$ or a density averaged in time. Decide with the domains.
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
   - *The tail* is a result of its own beside the map, from runs made ahead of time with the command line runner of step 5, against its own line from the series of the exact solution and not against Eq. (34). Only the errors that can be measured are shown. By the scatter measured so far, in runs of 50 000 particles, these are Nanbu's scheme at every step (some 500 runs at $\zeta=0.5$, some 80 000 at $\zeta=0.1$) and the second order at $\zeta=0.5$ (some 20 000 runs). The second order at $\zeta=0.1$ and the third order at any step would take a hundred million runs or more, and are given by the series alone. These numbers of runs are estimates, and the runs are yet to be made.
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
