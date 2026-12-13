# A bound on the error of the time step of H-DSMC

This note proves how large the error of the collision step of H-DSMC of the order $m$ can be: in one step, and after many steps at a fixed time. It is step 10 of [build-plan.md](build-plan.md), and Test 18 checks it. The article derives the method (its Section 2) and gives the error of one step for one quantity, the stress (its Eq. (32)), and its first term for a quantity that relaxes at one rate (Eq. (34)). What is added here is a bound for the whole distribution, for every gas whose collision rate has a bound, and what follows from it at a fixed time.

## What is proved, and what is not

| | For | The error is at most |
|---|---|---|
| Theorem 1, one step | every gas with a bound of its collision rate | $B_m\,\zeta^{m+1}$ in total variation |
| Theorem 2, a fixed time $T$ | the same | $B_m\,(e^{T}-1)\,\zeta^{m}$ in total variation |
| Theorem 3, a fixed time $T$ | Maxwell molecules | $B_m\,T\,\zeta^{m}$ times the distance of the start from equilibrium, in a weaker distance |
| Proposition 4, a quantity that relaxes at one rate $\lambda$ | Maxwell molecules | $(\lambda\zeta)^{m+1}/(m+1)!$ in one step, $\lambda T\,(\lambda\zeta)^m/(m+1)!$ at the time $T$, as a share of the quantity at the start |
| Proposition 5, the particles | one step of a cell of independent particles | nothing more than the scheme, on average |

Here $\zeta$ is the collision fraction of the step, $T$ is counted in mean collision times, and

$$B_1=3,\quad B_2=\tfrac{13}{3},\quad B_3=\tfrac{25}{4},\quad B_4=\tfrac{541}{60},\quad B_5=\tfrac{4683}{360},\qquad B_m\approx 1.4427^{\,m+2}.$$

**Not proved:** that many steps of a cell of $N$ particles stay within a constant over $N$ of the scheme. What is known of it is in Section 7. Not covered either: a gas whose collision rate has no bound, and the error of taking flight and collisions in turn, which is of the second order in the step for every collision scheme and is no part of this note.

## 1. The collision step

The collision step solves, in one cell (the article's Eq. (6)),

$$\frac{\partial f}{\partial t}=\frac{1}{\mathrm{Kn}}\,[P(f,f)-\mu f],$$

with $\mu$ a bound of the collision rate, held constant, and $P$ the gain of the collisions with the dummy collisions that the bound brings. Write $s=\mu t/\mathrm{Kn}$ for the time in mean collision times, so that a step is $\zeta$ long, and $Q=P/\mu$. Then

$$\frac{df}{ds}=Q(f,f)-f. \tag{1}$$

Three things are used of $Q$, and nothing else:

- it is bilinear and symmetric;
- $Q(g,h)\ge0$ where $g\ge0$ and $h\ge0$;
- $\int Q(g,h)\,dv=\int g\,dv\int h\,dv$.

They hold for Maxwell molecules as they are. For hard spheres and variable hard spheres they hold as long as no pair of the gas collides at a rate above the bound: the step counts the pairs that do, and in the tests they are none or a few in a thousand million.

**The norm** is $\lVert g\rVert=\int\lvert g\rvert\,dv$. The distance $\lVert f-g\rVert$ of two distributions is their total variation: twice the largest difference of the share of the particles that the two put in any set of velocities. So a bound of $\lVert f-g\rVert$ bounds the error of every such share by half of it, and the error of the mean of any quantity $\varphi$ that is bounded by $\sup\lvert\varphi\rvert$ times it.

**Lemma 1.** $\lVert Q(g,h)\rVert\le\lVert g\rVert\,\lVert h\rVert$ for any two functions with a finite norm.

*Proof.* Split $g=g_+-g_-$ and $h=h_+-h_-$ into their positive and negative parts. $Q(g,h)$ is the sum of four terms $\pm Q(g_\pm,h_\pm)$, each of one sign, so $\lvert Q(g,h)\rvert\le Q(\lvert g\rvert,\lvert h\rvert)$, whose integral is $\lVert g\rVert\,\lVert h\rVert$. $\square$

## 2. The scheme is the series of the solution in the step

The groups of a step are $f_0=f$, the gas as the step found it, and

$$f_{j+1}=\frac{1}{j+1}\sum_{l=0}^{j}Q(f_l,f_{j-l}).$$

Each is a distribution: nonnegative, with $\lVert f_j\rVert=1$. The solution of (1) is Wild's sum (the article's Eq. (24)),

$$f(s)=\sum_{j\ge0}w_j(s)\,f_j,\qquad w_j(s)=e^{-s}\,(1-e^{-s})^j,$$

and the step of the order $m$ is

$$S_m(\zeta)f=\sum_{j=0}^{m}a^{(m)}_j(\zeta)\,f_j,$$

where $a^{(m)}_j$ is the series of $w_j$ in $\zeta$, cut after $\zeta^m$ (the article's Eq. (22)). Since $w_j$ begins with $\zeta^j$, the groups above $m$ have nothing left of their series. So the step is the series of the whole solution, cut after $\zeta^m$:

$$S_m(\zeta)f=\sum_{k=0}^{m}\frac{\zeta^k}{k!}\,\frac{d^kf}{ds^k}\bigg|_{s=0}. \tag{2}$$

This is how the article derives the method, and it is all that the proofs below use of it. The longest step, $\zeta\le2/(m+1)$, is where every $a^{(m)}_j$ is still nonnegative (the article's Eq. (25)).

## 3. One step

Let $b_0=1$ and

$$b_{n+1}=b_n+\sum_{k=0}^{n}\binom{n}{k}\,b_k\,b_{n-k}:\qquad b_n=1,\ 2,\ 6,\ 26,\ 150,\ 1082,\ 9366,\ \ldots$$

These are the derivatives at $s=0$ of $y(s)=1/(2e^{-s}-1)$, which solves $y'=y^2+y$ with $y(0)=1$. From $n=1$ on they are twice the ordered Bell numbers 1, 3, 13, 75, 541, 4683.

**Lemma 2.** Along any solution of (1) that starts from a distribution, $\lVert d^nf/ds^n\rVert\le b_n$ at every time.

*Proof.* For $n=0$ the norm is one, at every time: (1) keeps a distribution nonnegative and keeps its integral. Differentiating (1) $n$ times, by the rule of Leibniz for a bilinear $Q$,

$$f^{(n+1)}=\sum_{k=0}^{n}\binom{n}{k}\,Q\bigl(f^{(k)},f^{(n-k)}\bigr)-f^{(n)},$$

and by Lemma 1 the norm of the right hand side is at most $\sum_k\binom nk b_kb_{n-k}+b_n=b_{n+1}$. $\square$

**Theorem 1 (one step).** Let $f$ be a distribution and $f(\zeta)$ the solution of (1) that starts from it. For every order $m$ and every $\zeta\ge0$,

$$\lVert S_m(\zeta)f-f(\zeta)\rVert\le B_m\,\zeta^{m+1},\qquad B_m=\frac{b_{m+1}}{(m+1)!}.$$

*Proof.* By (2), $S_m(\zeta)f$ is the series of $f(s)$ about $s=0$ up to the order $m$, so the difference is the remainder of the series,

$$f(\zeta)-S_m(\zeta)f=\int_0^\zeta\frac{(\zeta-s)^m}{m!}\,f^{(m+1)}(s)\,ds,$$

and by Lemma 2 its norm is at most $b_{m+1}\int_0^\zeta(\zeta-s)^m/m!\,ds=b_{m+1}\,\zeta^{m+1}/(m+1)!$. $\square$

**The constant cannot be made smaller** without knowing more of the gas. Take sequences $(g_0,g_1,\ldots)$ with the norm $\sum\lvert g_j\rvert$ in the place of distributions, and let $Q$ send the $i$-th and the $j$-th unit sequence to the unit sequence $i+j+1$. It has the three properties of Section 1. From the unit sequence 0 the groups are the unit sequences, the solution is $(w_0(s),w_1(s),\ldots)$, and the error of a step is

$$E_m(\zeta)=\sum_{j=0}^{m}\bigl\lvert w_j(\zeta)-a^{(m)}_j(\zeta)\bigr\rvert+(1-e^{-\zeta})^{m+1},$$

which is $B_m\zeta^{m+1}$ to the first term in $\zeta$. For any gas the error of a step is at most $E_m(\zeta)$, since the groups have the norm one and the error is $\sum_j(w_j-a_j)f_j$; and $E_m(\zeta)\le B_m\zeta^{m+1}$, since the theorem holds for the sequences too. $E_m$ is a number that is computed from the probabilities of the step, and Test 18 computes it.

**How large it is.** At a short step the bound is small: for the third order at $\zeta=0.1$ it is $6.25\times10^{-4}$. At the longest step of an order it says little for the low orders, where the largest that a total variation can be is 2:

| Order | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| Longest step | 1 | 2/3 | 1/2 | 2/5 | 1/3 |
| $B_m\zeta^{m+1}$ there | 3 | 1.28 | 0.39 | 0.092 | 0.018 |
| $E_m(\zeta)$ there | 1.54 | 0.73 | 0.24 | 0.060 | 0.012 |

A bound in total variation holds for the worst gas and the worst quantity at once. The quantities of a flow are off by far less (Section 6).

## 4. A fixed time, for every gas with a bound

**Lemma 3.** For two distributions $f$ and $g$ and $\zeta\le2/(m+1)$,

$$\lVert S_m(\zeta)f-S_m(\zeta)g\rVert\le\Bigl(\sum_{k=0}^{m}\frac{\zeta^k}{k!}\Bigr)\lVert f-g\rVert\le e^{\zeta}\,\lVert f-g\rVert.$$

*Proof.* First, $\lVert f_j-g_j\rVert\le(j+1)\lVert f-g\rVert$ for the groups of the two. It holds for $j=0$, and if it holds up to $j$, then

$$f_{j+1}-g_{j+1}=\frac{1}{j+1}\sum_{l=0}^{j}\bigl[Q(f_l-g_l,f_{j-l})+Q(g_l,f_{j-l}-g_{j-l})\bigr]$$

has by Lemma 1 a norm of at most $\frac{1}{j+1}\sum_l[(l+1)+(j-l+1)]\,\lVert f-g\rVert=(j+2)\lVert f-g\rVert$. Up to the longest step the $a^{(m)}_j$ are nonnegative, so $\lVert S_mf-S_mg\rVert\le\sum_ja^{(m)}_j(j+1)\,\lVert f-g\rVert$. And $\sum_j(j+1)\,w_j(\zeta)=e^{\zeta}$, so $\sum_j(j+1)\,a^{(m)}_j(\zeta)$ is the series of $e^\zeta$ cut after $\zeta^m$. $\square$

**Theorem 2 (a fixed time).** Let $\zeta\le2/(m+1)$, $T=n\zeta$, and $f^n$ the gas after $n$ steps of the order $m$ from the distribution $f^0$. Then

$$\lVert f^n-f(T)\rVert\le B_m\,(e^{T}-1)\,\zeta^{m}.$$

*Proof.* Let $\epsilon_i=\lVert f^i-f(i\zeta)\rVert$. A step from $f^{i-1}$ and a step from $f((i-1)\zeta)$ differ by at most $e_m\epsilon_{i-1}$, with $e_m=\sum_{k\le m}\zeta^k/k!$ (Lemma 3), and the second differs from $f(i\zeta)$ by at most $B_m\zeta^{m+1}$ (Theorem 1). So $\epsilon_i\le e_m\epsilon_{i-1}+B_m\zeta^{m+1}$, and with $\epsilon_0=0$

$$\epsilon_n\le B_m\zeta^{m+1}\,\frac{e_m^{\,n}-1}{e_m-1}\le B_m\zeta^{m+1}\,\frac{e^{T}-1}{\zeta},$$

since $1+\zeta\le e_m\le e^{\zeta}$. $\square$

So one step is off by the order $m+1$ in the step and a fixed time by the order $m$, for every gas of Section 1 and with no more known of the start than that it is a distribution. The factor $e^T$ is the price of knowing no more: the total variation of two solutions of (1) is not known to shrink, and the proof lets it grow as fast as it can. The gas itself relaxes, and the error with it. For Maxwell molecules that can be proved.

## 5. A fixed time, for Maxwell molecules

For Maxwell molecules the collision rate of a pair does not depend on its speed, and Bobylev's form of the gain holds: with $\hat g(\xi)=\int e^{-i\xi\cdot v}g(v)\,dv$,

$$\widehat{Q(g,h)}(\xi)=\int_{S^2}\beta\Bigl(\frac{\xi\cdot\sigma}{\lvert\xi\rvert}\Bigr)\,\hat g(\xi_+)\,\hat h(\xi_-)\,d\sigma,\qquad\xi_\pm=\frac{\xi\pm\lvert\xi\rvert\sigma}{2},$$

with $\beta\ge0$, $\int\beta\,d\sigma=1$ and $\lvert\xi_+\rvert^2+\lvert\xi_-\rvert^2=\lvert\xi\rvert^2$. Take for the distance of two distributions with the same mean velocity

$$d(f,g)=\sup_{\xi\ne0}\frac{\lvert\hat f(\xi)-\hat g(\xi)\rvert}{\lvert\xi\rvert^2},$$

the metric of Gabetta, Toscani and Wennberg. It is finite where both have a finite energy. It is weaker than the total variation, but it holds the second moments: the pressure tensors of the two differ by at most $2d(f,g)$ along any direction.

**Lemma 4.** For distributions with one mean velocity, $d(Q(f_1,f_2),Q(g_1,g_2))\le\max\{d(f_1,g_1),d(f_2,g_2)\}$.

*Proof.* A transform of a distribution is at most one in size, so

$$\lvert\hat f_1(\xi_+)\hat f_2(\xi_-)-\hat g_1(\xi_+)\hat g_2(\xi_-)\rvert\le d(f_1,g_1)\,\lvert\xi_+\rvert^2+d(f_2,g_2)\,\lvert\xi_-\rvert^2\le\max\{\ldots\}\,\lvert\xi\rvert^2,$$

and $\beta$ integrates to one. $\square$

It follows, group by group, that $d(f_j,g_j)\le d(f,g)$ for the groups of two distributions, and then, the probabilities of a step being nonnegative and adding up to one, that a step does not move two gases apart, and neither does the solution, which is Wild's sum:

$$d(S_m(\zeta)f,S_m(\zeta)g)\le d(f,g)\quad(\zeta\le2/(m+1)),\qquad d(f(s),g(s))\le d(f,g).$$

The gas in equilibrium $M$ with the mean velocity and the energy of $f$ is left as it is by $Q$, so every group of $M$ is $M$, and $d(f_j,M)\le d(f,M)$.

**Theorem 3 (Maxwell molecules).** With $\zeta\le2/(m+1)$, $T=n\zeta$ and $M$ the gas in equilibrium of the start $f^0$,

$$d(f^n,f(T))\le n\,E_m(\zeta)\,d(f^0,M)\le B_m\,T\,\zeta^m\,d(f^0,M).$$

*Proof.* One step from $f$: $S_m f-f(\zeta)=\sum_j(a_j-w_j)f_j$, and the $a_j-w_j$ add up to nothing, so $M$ can be taken from every $f_j$:

$$d(S_mf,f(\zeta))\le\sum_j\lvert a_j-w_j\rvert\,d(f_j,M)\le E_m(\zeta)\,d(f,M).$$

Then, as in Theorem 2 but with steps that do not move two gases apart, $\epsilon_i\le\epsilon_{i-1}+E_m(\zeta)\,d(f((i-1)\zeta),M)$, and $d(f(s),M)\le d(f^0,M)$. $\square$

The error at a fixed time is now of the order $m$ with a constant that grows as the time and not as its exponential, and it is in proportion to how far from equilibrium the gas began.

## 6. The quantities of a flow

A flow feels the collision step through a few quantities: the stress, the heat flux, the share of a beam that has not yet collided. The stress and the heat flux are not bounded, so Theorems 1 and 2 do not hold them, but for Maxwell molecules all three are simpler than the distribution.

**Proposition 4.** Let $q$ be linear in the distribution, and let it relax at one rate along every solution of (1): $dq/ds=-\lambda q$. Then one step of the order $m$ leaves

$$p_m(\lambda\zeta)=\sum_{k=0}^{m}\frac{(-\lambda\zeta)^k}{k!}$$

of it, where the equation leaves $e^{-\lambda\zeta}$. For $\lambda\zeta\le1$,

$$\lvert p_m(\lambda\zeta)-e^{-\lambda\zeta}\rvert\le\frac{(\lambda\zeta)^{m+1}}{(m+1)!},\qquad\lvert p_m(\lambda\zeta)^n-e^{-\lambda T}\rvert\le\lambda T\,\frac{(\lambda\zeta)^{m}}{(m+1)!}\quad(T=n\zeta).$$

*Proof.* $q$ is linear, so by (2) the step leaves the series of $q(s)=q(0)e^{-\lambda s}$ cut after $\zeta^m$. The first bound is the remainder of the series of $e^{-x}$, whose derivatives are at most one for $x\ge0$. For the second, $\lvert a^n-b^n\rvert\le n\,\lvert a-b\rvert\max\{\lvert a\rvert,\lvert b\rvert\}^{n-1}$, and both $p_m(x)$ and $e^{-x}$ lie between 0 and 1 for $0\le x\le1$. $\square$

The first bound is the article's Eq. (34), now as a bound and not as a first term. The second is not sharp at a long time: the error at the time $T$ is $\lambda T\,e^{-\lambda T}(\lambda\zeta)^m/(m+1)!$ to its first term, which is largest at $\lambda T=1$ and then dies away with the quantity.

For Maxwell molecules that scatter evenly, the gas of the tests, the rates are

| Quantity | The share of a beam not yet collided | The stress | The heat flux | The fourth moment of the speed |
|---|---|---|---|---|
| $\lambda$ | 1 | 1/2 | 1/3 | 1/3 |

A step is at most $2/(m+1)$ long, so $\lambda\zeta\le1$ always. For the stress at the longest step of each order the error of one step is at most 0.125, $6.2\times10^{-3}$, $1.6\times10^{-4}$, $2.7\times10^{-6}$ and $3.0\times10^{-8}$ of the stress, for the orders 1 to 5.

**Every moment** of Maxwell molecules obeys the same kind of statement, with other constants. The moments of a degree obey equations that hold only moments of that degree and lower, so the moments up to any degree solve a closed set of equations $dz/ds=F(z)$ with $F$ a polynomial. A moment is linear in the distribution, so by (2) a step gives the series of the solution of that set, cut after $\zeta^m$: the step is the Taylor method of the order $m$ for the moments. Its error is of the order $m+1$ in one step and $m$ at a fixed time, by the theory of such methods. For a gas with no direction, in the moments $z_n=\langle v^{2n}\rangle/\langle v^{2n}\rangle_{eq}$, the set is that of Krook and Wu,

$$\frac{dz_n}{ds}=-z_n+\frac{1}{n+1}\sum_{k=0}^{n}z_kz_{n-k},\qquad z_0=z_1=1,$$

which is linear up to $z_3$ and has the square of $z_2$ in $z_4$. Test 18 runs the step on it for the eighth moment, $z_4$, against the exact solution of Bobylev and of Krook and Wu.

## 7. The particles

The theorems are of the scheme: of what a step does to a distribution. A cell holds $N$ particles.

**Proposition 5 (one step from independent particles).** Let the $N$ particles of a cell be drawn independently from $f$, and let the step be made as it is meant: the partners of a collision are drawn among the particles of their groups without regard to their velocities, a pair that the acceptance test turns down joins its group all the same, no two particles are made to collide whose velocities go back to a particle in common, and the groups hold $Na^{(m)}_j$ particles on average. Then the mean of the gas after the step, over the draws, is $S_m(\zeta)f$ exactly, for any $N$.

*Proof.* Follow one particle that ends in the group $k$ back through its collisions. The particles that it goes back to, at the start of the step, are $k+1$ different ones: if one came up twice, two particles that go back to it would have been made to collide. Which particles they are does not depend on any velocity. So they are $k+1$ independent draws from $f$, and the particle has the distribution that its collisions make of them. A particle of the group $k$ is made from one of the group $l$ and one of the group $k-1-l$ with $l$ drawn evenly, so by induction it has the distribution $\frac1k\sum_lQ(f_l,f_{k-1-l})=f_k$. The mean of the gas is then $\sum_j(\text{mean share of the group }j)\,f_j=S_m(\zeta)f$. $\square$

So in one step of a new cell the only error of the particles is their scatter. Two particles are independent after the step unless they go back to a particle in common. A particle goes back to $m+1$ at the most, and at most $2^m$ particles go back to any one, so each particle depends on a number of others that the order alone bounds, and the mean of a bounded quantity over the cell scatters by a constant over $\sqrt N$.

The solver keeps apart the particles that go back to one in common (it calls them a family), does three more things beyond the article's procedure so that the groups hold $Na_j$ on average in a cell of any size (build-plan.md, Section 3), and counts where a step could not be made as meant. That the groups hold their shares is one of its checks and is not proved here.

**Many steps are not proved.** After a step the particles of a cell are no longer independent: two that have met are not, and all of them together keep the momentum and the energy of the cell. What is known:

- *There is an error of the order $1/N$, in every scheme.* A collision keeps the momentum of its pair, so the part of the stress of a gas that lies in the mean velocities of its cells does not relax at all: $1/N$ of it, for particles that come into their cells at random. The rest relaxes a little faster than in a large cell. For Bird's scheme and Maxwell molecules this is exact (build-plan.md, Section 11, item 1). So the most that can hold for the particles at a fixed time is a bound $C\zeta^m+C'/N$, with the scatter beside it.
- *That it holds is what the runs say*, and no more than that. In Test 18, cells of 100 000 and of 4 million particles taken to the time 2 in 2 to 24 steps are on the scheme to parts in $10^5$ of the stress, for the orders 1 to 5 (Section 8). H-DSMC of the orders 2 to 4 in cells of 10 to 50 particles leaves 0.002 to 0.004 more of a stress at $t=4$ than the exact answer of a small cell has (the same item).
- *For Nanbu's scheme*, the first order, Babovsky and Illner proved that the particles converge to the solution as $N$ grows. A proof for the rounds of a higher order would follow the same lines, with the groups of a step in the place of the pairs. It is not written.

## 8. How it is checked

Test 18 (build-plan.md, Section 7) has two parts, and its results are in `results/test-18.json` and `results/test-18-high-orders.json`.

1. *The scheme, from the probabilities of the solver.* $E_m(\zeta)$ of Section 3 against $B_m\zeta^{m+1}$; what a step leaves of a quantity at the rates 1, 1/2 and 1/3, as the sum over the groups of the probabilities times what each group holds; and the eighth moment by the equations of Krook and Wu. Each in one step and at the time 2, for the orders 1 to 5 and steps down to a sixteenth of the longest. These are numbers without scatter. Every one is under its bound, and their slopes are $m+1$ and $m$: 1.93, 2.94, 3.95, 4.96 and 5.96 for $E_m$ between an eighth and a sixteenth of the longest step, and 1.02, 2.02, 3.02, 4.02 and 5.03 for the stress at the time.
2. *The particles, in one step and at the time 2*: the stress of a gas that is hotter along one axis, and the share of its particles that have not yet collided, against the exact answers and against what the scheme gives. Where the error of the particles stands clear of their scatter by four of its own errors, its slope is fitted.

What the particles show, in 4000 runs of 100 000 and 1250 runs of 4 million:

| Order | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| The stress, one step: the slope | 1.903 ± 0.001 | 2.95 ± 0.04 | 3.2 ± 0.5 | under the scatter | under the scatter |
| The stress, the time 2: the slope | 1.144 ± 0.001 | 2.17 ± 0.02 | 2.9 ± 0.4 | under the scatter | under the scatter |
| What the scheme has over the same steps | 1.902 and 1.143 | 2.94 and 2.19 | 3.96 and 3.17 | | |
| Not collided, the time 2: the slope | 0.924 | 2.464 ± 0.002 | 3.33 ± 0.01 | 4.1 ± 0.6 | under the scatter |
| What the scheme has over the same steps | 0.924 | 2.464 | 3.32 | 4.31 | |

All 240 numbers measured are within 3.2 of their errors of what the scheme gives. The slopes at the steps that an order takes are not yet $m+1$ and $m$, for the scheme as for the particles: the longest step of an order is not a short one. The third order is seen in the stress at 13 to 19 of its errors and its slope is known to half a unit. The error of the fourth order in the stress is $2.6\times10^{-6}$ at its longest step and that of the fifth $3\times10^{-8}$, a quarter and a three-hundredth of the scatter of the longer run: for them the particles say only that the stress is on the exact answer to a part in $10^5$, and the scheme without particles is what shows the order. The share that has not collided after one step shows every order, the fifth with the slope 5.92 ± 0.12, but it is a count of the particles that a step leaves untouched and has nothing of the collisions in it.

## References

- E. Wild, On Boltzmann's equation in the kinetic theory of gases, Proc. Cambridge Philos. Soc. 47, 602 (1951): the sum of Section 2.
- A.V. Bobylev, Exact solutions of the Boltzmann equation, Sov. Phys. Dokl. 20, 820 (1976), and M. Krook and T.T. Wu, Formation of Maxwellian tails, Phys. Rev. Lett. 36, 1107 (1976): the exact solution; the equations of the moments are in Krook and Wu, Exact solutions of the Boltzmann equation, Phys. Fluids 20, 1589 (1977).
- A.V. Bobylev, The method of the Fourier transform in the theory of the Boltzmann equation for Maxwell molecules, Dokl. Akad. Nauk SSSR 225, 1041 (1975): the form of the gain in Section 5.
- G. Gabetta, G. Toscani and B. Wennberg, Metrics for probability distributions and the trend to equilibrium for solutions of the Boltzmann equation, J. Stat. Phys. 81, 901 (1995): the distance of Section 5.
- H. Babovsky and R. Illner, A convergence proof for Nanbu's simulation method for the full Boltzmann equation, SIAM J. Numer. Anal. 26, 45 (1989).
- E. Gabetta, L. Pareschi and G. Toscani, Relaxation schemes for nonlinear kinetic equations, SIAM J. Numer. Anal. 34, 2168 (1997): schemes that cut Wild's sum in $1-e^{-\zeta}$ and not in $\zeta$, as the time relaxed method does. Trazzi, Pareschi and Wennberg (SIAM J. Sci. Comput. 31, 1379, 2009) say of them, without a proof, that they are of the order $m$ in time.

Of these, the papers of 1975, 1977, 1989, 1995 and 1997 were not opened for this note: what is taken from them is the form of the gain, the equations of the moments, the distance and the statement of the convergence, as later texts give them. The equations of the moments are checked here against the exact solution and against the particles (Test 18 and its checks). The proofs of Sections 3, 4 and 6 use nothing that is not in the article.
