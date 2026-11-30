# Build plan

This file says what this repository is to hold, in enough detail to start building it without any other context. Nothing is built yet.

## 1. Purpose

Build a particle solver for rarefied gas flows that runs the high-order direct simulation Monte Carlo method (H-DSMC) of any order beside the standard collision schemes, and use it to run a fixed set of fifteen tests. The tests answer one question: in which problems does the order of the collision step change the answer, by how much, and at what cost?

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

## 4. The methods to implement

Every test compares the same five lines, so the solver needs all of them behind one interface.

1. **Nanbu's scheme**, Eq. (7), in Babovsky's form: $N\zeta/2$ pairs chosen without replacement, so a particle collides at most once in a step. It is H-DSMC of order 1 and needs $\zeta\le1$.
2. **Bird's DSMC**, the no time counter scheme: $N\zeta/2$ pairs picked one after another from all the particles of the cell, with replacement, so a particle may collide again within the step. It takes any $\zeta$.
3. **H-DSMC of order $m$**, as in Section 3 above. The tests use $m=2$ and $m=3$; the code must take any order, and the article's figures go to $m=5$.
4. **The exact weights**, for Test 14 only: the same groups sampled with $e^{-\zeta}(1-e^{-\zeta})^j$, Eq. (24), cut off at a high group. These are the weights of the time relaxed methods and take any $\zeta$.
5. **The reference**: the exact answer where a test has one, and otherwise a run at a step so short that the method no longer matters.

All of them use the same acceptance test, $\alpha<\sigma_T c_r/(\sigma_T c_r)_{max}$ with $\alpha$ uniform in $[0,1)$, and the same collision models.

## 5. Gas models

| Model | Used by | Notes |
|---|---|---|
| Maxwell molecules, isotropic scattering | Tests 1, 3 to 6, 8, 10, 14, 15 | The collision rate does not depend on the relative speed: $\mu$ is exact and no pair is turned down. A collision keeps the velocity of the centre of mass and turns the relative velocity to a direction uniform on the sphere. |
| Hard spheres | Tests 2, 5, 6 | Rate proportional to the relative speed: needs the bound and dummy collisions. |
| Variable hard spheres | Tests 9, 11 | The model of the paper. |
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
| 4 | 3.2 | One map of the error | Maxwell | 0D | Error of one step in four quantities, against their rates of relaxation | Eq. (34) |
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
- **Rates of relaxation for Test 4**, in units of the collision rate: the unscattered beam 1, the stress 1/2, the heat flux 1/3, the fourth moment 1/3, the parameter of the BKW solution 1/6.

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

**One cell of Maxwell molecules** (time in mean collision times, unit temperature)

- A gas hotter along one axis than across it: the anisotropy $T_x-(T_y+T_z)/2$ decays as $e^{-t/2}$. One step of order $m$ leaves $\sum_{k\le m}(-\zeta/2)^k/k!$ of it. At $\zeta=0.3$ the error of one step, as a share, is 1.2%, $6.3\times10^{-4}$, $2.4\times10^{-5}$, $7.2\times10^{-7}$ and $1.8\times10^{-8}$ for orders 1 to 5.
- A gas with a heat flux $\tfrac12\langle c_x c^2\rangle$ and no net momentum: the flux decays as $e^{-t/3}$.
- The share of particles that have not yet collided decays as $e^{-t}$. Nanbu's scheme at $\zeta=0.5$ leaves $0.5^n$ after $n$ steps; Bird's scheme follows $e^{-t}$ at any $\zeta$.
- Bird's scheme follows $e^{-t/2}$ in the anisotropy at $\zeta=0.5$, 1 and 2, within the scatter. Nanbu's at $\zeta=0.5$ leaves $0.75^n$.
- The BKW solution, with $K(t)=1-e^{-t/6}$ and $K\ge3/5$:

$$f(v,t)=\frac{e^{-v^2/2K}}{(2\pi K)^{3/2}}\left[\frac{5K-3}{2K}+\frac{1-K}{2K^2}\,v^2\right]$$

  Its fourth moment is $\langle v^4\rangle=15K(2-K)$.

- Steps needed to follow the anisotropy over one mean collision time to within 0.1%: 126, 5, 2, 3 and 3 for orders 1 to 5 (the higher orders are held up by $\zeta\le2/(m+1)$).

**Hard spheres**

- The collision frequency of a particle of speed $c$ in a gas at rest in equilibrium, with $x=\beta c$ and $\beta=\sqrt{m/2kT}$:

$$\frac{1}{\tau_b}=\frac{n\pi d^2}{\beta}\left[\frac{e^{-x^2}}{\sqrt\pi}+\left(x+\frac{1}{2x}\right)\mathrm{erf}(x)\right]$$

  Its mean over the gas must come out as $\sqrt2\,n\pi d^2\bar c$.

**Every method**

- Momentum and energy of a cell are kept by every collision step, to rounding.
- A gas at rest in equilibrium stays as it is, for every method and order.
- The same seed gives the same result, on every platform the code runs on.

## 9. What gets built

1. **A core library**: particles, cells, the collision models of Section 5, and the collision schemes of Section 4 behind one interface, so that a test names its scheme and nothing else changes.
2. **Domains and boundaries** of Section 6, with both splittings.
3. **A browser build** of the core, for the tests that the article runs live in the reader's browser: Tests 1 to 4, 8 and 14. These must run in about a second on a phone, with some $10^4$ to $10^5$ particles.
4. **A command line runner** for the tests that are run ahead of time: Tests 5 to 7, 9 to 13 and 15. One command for each test, with the method, the step and the seeds as arguments.
5. **Results as data.** Each run writes one JSON file with the test, the method, $\zeta$, the seeds, every parameter, the version of the code, and the measured quantities with their mean and spread. The article draws its figures from these files and never from numbers typed by hand.
6. **Tests of the code itself**: the checks of Section 8, run on every change.

## 10. Order of work

1. The probabilities, the counts and the checks on them (no particles yet).
2. One cell of Maxwell molecules with Nanbu's scheme, Bird's scheme and H-DSMC of any order; the one-cell checks of Section 8.
3. The browser build, and Tests 1, 3, 4 and 14. This is part 3.1 and 3.2 of the article.
4. Hard spheres with the bound and dummy collisions; Test 2.
5. One dimension between two planes, walls, both splittings; Tests 5, 6, 8 and 10.
6. The radial and the axisymmetric domains; Tests 9 and 11.
7. H-DSMC for a mixture, derived and checked first (Section 11); Tests 7, 12 and 13.
8. The parallel collision step; Test 15.

Each step ends with its results as data files and its checks passing.

## 11. Open decisions

These are not settled. Settle each before the work that depends on it.

1. **Language and build.** The core has to run both natively, for the long runs, and in a browser, for the live tests. Recommended: Rust, compiled natively for the runner and to WebAssembly for the browser, so that one kernel serves both and the parallel step of Test 15 has real threads. Alternatives: TypeScript throughout (simplest in the browser, slow for the two-dimensional runs), or C++ with Emscripten.
2. **H-DSMC for a mixture.** The article derives the method for one gas. For Tests 7, 12 and 13 the derivation has to be carried through for several gases, with a bound of the collision rate for each pair, and checked as the single-gas method was: the probabilities add up to one, the method reduces to the single-gas one when the gases are alike, and the drift between two gases of Maxwell molecules decays at the exact rate. It is to be added to the article before those tests are run.
3. **Kuhlthau's data.** Test 9 needs the measured torques and the gas of the experiment from the original report (A.R. Kuhlthau, "Recent low density experiments using rotating cylinder techniques", Proc. First Int. Symp. on Rarefied Gas Dynamics, 1960).
4. **The size of Test 12.** At 2.76 Pa the mean free path is of the order of millimetres and the cylinder is a metre across. Decide whether to run it at full size or scaled down, with cells no larger than a mean free path either way.
5. **Hardware for Test 15.** It needs a machine with many cores, or a GPU, and a decision on which.
6. **Licence.** None is chosen yet.

## 12. Out of scope

- Chemistry, internal energy of molecules, ionisation, and dense-gas effects.
- Complex geometry and unstructured grids. The domains of Section 6 are all that the tests need.
- A general-purpose DSMC code. This solver exists to run the fifteen tests well and to make them reproducible.
