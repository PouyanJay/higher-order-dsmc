# H-DSMC and charged particles

This note asks whether H-DSMC carries over to the collisions of charged particles, and what it is worth there. It is step 11 of [build-plan.md](build-plan.md), and Test 19 measures what it says. The article has nothing on charged particles: all of this is beyond it.

## The answer

| Question | Answer |
|---|---|
| Does H-DSMC carry over, as a scheme? | Yes, with nothing changed. What the schemes of plasma physics make is a gas whose pairs all collide at one rate, and every collision step takes it. The bound of [error-bound.md](error-bound.md) holds for it as it stands. |
| Does it bring a higher order? | No. Its order is the order at which it comes to that gas. The gas is itself off the plasma by the first order of the time for which a pair is kept, and no collision step takes that away. |
| Is it nearer than the schemes of Takizuka and Abe and of Nanbu, at the same cost? | No. In Test 19 it is a little farther, as Bird's scheme is: the error that H-DSMC removes has the sign opposite to the one that it leaves, and with it removed the other stands alone. |
| What does set the schemes apart? | How the angle of a collision is drawn. Between the four ways of Test 19 the error changes by a factor of about twenty or more, and between the methods, with the three ways of the papers, by less than two. |

So step 11 does not find the case in which H-DSMC is ahead. It finds why not: the error of a plasma scheme is not the error of the order in which collisions follow one another, which is the one that H-DSMC is made to remove. It is the error of giving a particle one partner where it has all the others at once.

## 1. The plasma, and a pair kept together

Charged particles of one kind, of the number density $n$, deflect one another at every distance up to the screening length. Nearly all of it is by small angles, and what counts is their sum. Take two particles of the relative velocity $g$, and keep them together for a time $t$ as if each were the only partner of the other. Their centre of mass and the length of $g$ are kept, and the direction of $g$ wanders over the sphere. How far is said by one number,

$$s=\frac{\Gamma\,t}{g^{3}},\qquad \Gamma=\frac{\ln\Lambda}{4\pi}\Bigl(\frac{q^{2}}{\varepsilon_0\,m_r}\Bigr)^{2} n, \tag{1}$$

with $q$ the charge, $m_r$ the reduced mass and $\ln\Lambda$ the Coulomb logarithm. Write a function of the direction of $g$ as a sum of spherical harmonics. The wandering multiplies the harmonic of the degree $l$ by $e^{-l(l+1)s/2}$: the mean of the cosine of the angle turned is $e^{-s}$.

In the plasma no pair is alone: every particle is turned by all the others at once, each for an instant. For a quantity $\varphi(v)$ of a particle, the mean over the gas changes at the rate

$$\frac{d\langle\varphi\rangle}{dt}=\frac12\,\bigl\langle\,\mathcal L\,[\varphi(v)+\varphi(w)]\,\bigr\rangle, \tag{2}$$

where the mean on the right is over the pairs $(v,w)$ of independent particles, and $\mathcal L$ acts on the direction of their relative velocity: it multiplies the harmonic of the degree $l$ by $-l(l+1)\,\Gamma/(2g^{3})$. This is the equation of Landau, written for the means.

## 2. The schemes of plasma physics make a gas of their own

Takizuka and Abe (1977) and Nanbu (1997) take a step of a time $\varepsilon$ so: every particle is put in one pair, and each pair is turned once, by an angle drawn for $s=\Gamma\varepsilon/g^{3}$. They differ in how the angle is drawn (Section 4). Whatever the way, turning a pair multiplies the harmonic of the degree $l$ by a number $\lambda_l(s)$, the mean of the Legendre polynomial $P_l$ of the cosine of the angle, and

$$\lambda_l(s)=1-\tfrac12\,l(l+1)\,s+c_l\,s^{2}+\dots \tag{3}$$

The first two terms are what makes it a scheme for the plasma (Bobylev and Nanbu, 2000). The number $c_l$ is the choice of the scheme. Write $K_s$ for the turning of a pair. One step from independent particles changes a mean by

$$\langle\varphi\rangle_{\text{after}}-\langle\varphi\rangle_{\text{before}}=\frac12\,\bigl\langle\,(K_s-1)\,[\varphi(v)+\varphi(w)]\,\bigr\rangle. \tag{4}$$

Dimarco, Caflisch and Pareschi (2010) saw what this is: one step, of the length $\varepsilon$, of the first order scheme for the equation

$$\frac{d\langle\varphi\rangle}{dt}=\frac{1}{2\varepsilon}\,\bigl\langle\,(K_s-1)\,[\varphi(v)+\varphi(w)]\,\bigr\rangle,\qquad s=\frac{\Gamma\varepsilon}{g^{3}}. \tag{5}$$

And (5) is the Boltzmann equation of a gas: one in which a particle collides at the rate $1/\varepsilon$ with a partner drawn from all the others alike, and a collision turns the pair as $K_s$ does. Call it **the gas of the time $\varepsilon$**. Its collision rate does not depend on the relative speed, as that of Maxwell molecules does not; only the angle does.

## 3. H-DSMC carries over

The build plan asked what the collision fraction could be, when charged particles all deflect one another all the time. The answer is in (5). A collision of the gas of the time $\varepsilon$ is a pairing, and the collision fraction of a step $\Delta t$ is

$$\zeta=\frac{\Delta t}{\varepsilon},$$

the step over the time for which a pair is kept. Then:

- **Nanbu's scheme at $\zeta=1$**, where every particle is in one pair, is the scheme of Takizuka and Abe and of Nanbu. It is H-DSMC of the first order at its longest step.
- **H-DSMC of the order $m$** takes the gas at $\zeta\le 2/(m+1)$, with its groups and its probabilities as they are. The bound of the collision rate is exact, so there are no dummy collisions.
- **Bird's scheme** takes it too, at any step, and in one cell it has no error of the step. This is the scheme of Dimarco, Caflisch and Pareschi.
- **The bound of step 10 holds as it stands.** Theorems 1 and 2 of [error-bound.md](error-bound.md) ask only that the collision rate have a bound: one step of the order $m$ is within $B_m\,\zeta^{m+1}$ of the gas of the time $\varepsilon$, in total variation.

Nothing of the solver is changed. The gas is one more collision model, `hdsmc::charged`, beside Maxwell molecules and hard spheres.

## 4. What it carries over to

H-DSMC of the order $m$ comes to the gas of the time $\varepsilon$ with the error $\zeta^{m}$. The plasma is something else, and there are two errors to tell apart:

| | Between | Its size | What removes it |
|---|---|---|---|
| The error of the step | the scheme and the gas of the time $\varepsilon$ | $\zeta^{m}$ at a fixed time | a higher order, or Bird's scheme |
| The error of the gas | the gas of the time $\varepsilon$ and the plasma | $\varepsilon$ | a shorter $\varepsilon$, and nothing else |

**The error of the gas is of the first order.** Set (5) beside (2). By (3), on the harmonic of the degree $l$,

$$\frac{K_s-1}{\varepsilon}=\mathcal L+c_l\,\frac{\Gamma^{2}\varepsilon}{g^{6}}+\dots \tag{6}$$

The first term is the plasma. The second is what is left of keeping one partner for the whole time $\varepsilon$: a pair that has turned a little turns the less for it, where in the plasma the particle has all the others for partners, each for an instant. It is there at every instant, whatever the collision step does.

**The order of H-DSMC cannot reach it.** A step of the order $m$ needs $\zeta\le 2/(m+1)$, that is $\varepsilon\ge(m+1)\,\Delta t/2$: the time for which a pair is kept cannot be shorter than the step. So in the step, the whole is of the first order for every $m$, and a higher order asks for a longer $\varepsilon$ at one step. The fair comparison is at one cost. A particle of the gas of the time $\varepsilon$ collides once in a time $\varepsilon$, with whatever method: at one $\varepsilon$ all the methods make as many collisions, and they share the error of the gas.

**No way of drawing the angle removes it either**, for the distribution as a whole. That would take $c_l=0$ for every $l$. But $\lambda_2=1-3s$ gives the mean of $\mu^{2}$ as $1-2s$, with $\mu$ the cosine of the angle, and the mean of $\mu^{4}$ is never under the square of that, so

$$\lambda_4=\tfrac18\,\bigl\langle 35\mu^{4}-30\mu^{2}+3\bigr\rangle\;\ge\;1-10s+\tfrac{35}{2}\,s^{2}.$$

A law that is right for the second harmonic is off for the fourth by $\tfrac{35}{2}s^{2}$ at the least. Some part of the distribution is always off by the first order of $\varepsilon$. Giving a particle $n$ partners in a step in the place of one makes $\varepsilon$ the step over $n$: the error goes down as the number of collisions goes up, and no faster. This is an argument on the leading terms and not a theorem: it leaves aside the slowest pairs, of which more below.

**What is known.** Bobylev and Nanbu have the error of their scheme as of the first order by the same expansion. Bobylev and Potapenko (2013) prove no more than the order one half, because $g^{-3}$ has no bound at small relative speeds, and say that the proof can likely be made stronger. Wang and others (2008) measured the order one half in cells of 3200 particles and less; Dimarco, Caflisch and Pareschi measured an order that tends to one in cells of two million. No scheme of pairs with an order above one was found in the papers read (see the end of this note).

## 5. The stress, and the four ways of drawing the angle

**The moments up to the third see one harmonic.** For two particles of one kind, $v=V+g/2$ and $w=V-g/2$, with $V$ the velocity of the centre of mass. If $\varphi$ is a polynomial of the degree three at the most, $\varphi(v)+\varphi(w)$ is even in $g$ and of the degree two in it at the most: it has the harmonics 0 and 2 alone. So the stress and the heat flux, and every other moment up to the third, see of a way of drawing the angle the one number $\lambda_2(s)$: what a collision leaves of the part of the stress that the pair carries.

| The angle | How it is drawn | $\lambda_2(s)$ to the second order | $c_2$ |
|---|---|---|---|
| Takizuka and Abe | the tangent of half of it is normal, of the variance $s/2$ | $1-3s+9s^{2}$ | $9$ |
| Nanbu | its cosine $\mu$ has the density $e^{A\mu}$, with the mean $e^{-s}$ | $1-3s+\tfrac92 s^{2}$ | $\tfrac92$ |
| One angle, of the cosine $1-s$ | nothing is drawn; half a turn above $s=2$ (Bobylev and Nanbu) | $1-3s+\tfrac32 s^{2}$ | $\tfrac32$ |
| One angle, for the stress | nothing is drawn; the cosine is $\sqrt{1-2s}$, and a quarter of a turn above $s=\tfrac12$ | $1-3s$ exactly, up to $s=\tfrac12$ | $0$ |

A pair kept alone has $e^{-3s}$, with $c_2=\tfrac92$ as Nanbu's. The last row is not from a paper. It is the law that (6) asks for, if the stress is what is wanted: with it the gas of the time $\varepsilon$ changes every moment up to the third at the rate of the plasma, for the distribution that it has, but for its slowest pairs.

**Two errors of opposite sign.** Suppose for a moment that $s$ were the same for every pair, as it would be if the deflection did not depend on the relative speed. Then everything is closed. The stress of the plasma falls by $e^{-3s/2}$ in a time $\varepsilon$. One step of the scheme of every particle in one pair leaves $(1+\lambda_2)/2$ of it, by (4). The gas of the time $\varepsilon$, which Bird's scheme makes, leaves $e^{-(1-\lambda_2)/2}$. Against the plasma they are off, in the time $\varepsilon$, by

$$\underbrace{\Bigl(\frac{c_2}{2}-\frac98\Bigr)s^{2}}_{\text{every particle in one pair}}\qquad\text{and}\qquad\underbrace{\frac{c_2}{2}\,s^{2}}_{\text{Bird's scheme, and H-DSMC up to its order}}.$$

| The angle | Every particle in one pair | Bird's scheme |
|---|---|---|
| Takizuka and Abe | $+\tfrac{27}{8}s^{2}$ | $+\tfrac92 s^{2}$ |
| Nanbu | $+\tfrac98 s^{2}$ | $+\tfrac94 s^{2}$ |
| One angle, of the cosine $1-s$ | $-\tfrac38 s^{2}$ | $+\tfrac34 s^{2}$ |
| One angle, for the stress | $-\tfrac98 s^{2}$ | $0$ |

A pair kept too long turns too little: too much of the stress is left, the $c_2$ of both columns. And pairing all the particles at once, from the gas as it was at the start of the step, takes too much: that is the $-\tfrac98$, the error of the first order scheme, the one that H-DSMC is made to remove. With the angles of Takizuka and Abe and of Nanbu the first is the larger, and removing the second makes the whole larger: with Nanbu's angle, twice as large. Only with the angle made for the stress is the error of the step all that there is; then H-DSMC of the order $m$ has its order, by Proposition 4 of [error-bound.md](error-bound.md), and Bird's scheme is exact.

**In the plasma, $s$ is not the same for every pair**, and the slowest pairs change the picture. A pair of a relative speed under about $(\Gamma\varepsilon)^{1/3}$ has an $s$ of one or more: it is turned as far as its law goes, and no further, where the expansion (6) would have it turned without end. The share of the stress that such pairs should take goes as $\varepsilon^{4/3}$. So the gas of the time $\varepsilon$ with the angle for the stress is off the plasma, in the rate of the stress, by the order $4/3$ and not by nothing; and with the other three angles the first order is reached slowly, the slope being under one at every $\varepsilon$ in use. Section 6 has the numbers.

## 6. What Test 19 measures

The test is one cell of charged particles of one kind, at rest, with the temperature 1.4 along one axis and 0.8 across it, in the unit of time in which a small difference of the temperatures falls at the rate one at the temperature one ($\Gamma=10\sqrt\pi$). It measures the share of the difference that is left at the time 1. Every method is run on the gas of the time $\varepsilon$ at the longest step that it takes, so that at one $\varepsilon$ all make as many collisions: Nanbu's scheme at $\zeta=1$, which is the scheme of every particle in one pair, H-DSMC of the second and third orders at $\zeta=2/3$ and $1/2$, and Bird's scheme. [build-plan.md](build-plan.md), Section 7, has how it is built.

**The gas against the plasma, with no particles.** How far the gas of the time $\varepsilon$ is under the plasma in the rate at which the difference falls at the start, by a sum over the pairs of the gas at the start, for $\varepsilon$ the time of the test over 10 to 160:

| The angle | $1/10$ | $1/20$ | $1/40$ | $1/80$ | $1/160$ | The slope in the end |
|---|---|---|---|---|---|---|
| Takizuka and Abe | 28.4% | 18.9% | 11.9% | 7.2% | 4.2% | 0.95 |
| Nanbu | 21.8% | 13.5% | 8.0% | 4.6% | 2.5% | 0.97 |
| One angle, of the cosine $1-s$ | 11.9% | 6.7% | 3.6% | 1.9% | 1.0% | 0.98 |
| One angle, for the stress | 5.3% | 2.4% | 1.0% | 0.4% | 0.2% | 1.33 |

The slope in the end is that between the last two of ten halvings of $\varepsilon$. Over the times in use the first three are flatter: Nanbu's angle has 0.69 between the first two columns and 0.85 between the last two. That is the slow pairs: the first order is where these laws end, and they are slow to get there, which is why an order of one half was measured in small cells (Section 4).

**The particles.** What is left at the time 1, in 100 runs of 250 000 particles. The plasma leaves $0.4111\pm0.0004$, a number made by runs ahead of time, since no formula gives it ([build-plan.md](build-plan.md), Section 7). The error of each number of the table is 0.0005 to 0.0007.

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
- **The scheme of every particle in one pair is nearer the plasma than both, at every time and with every angle.** With the angle of Takizuka and Abe, Bird's scheme and H-DSMC are off by 1.0 to 1.1 times as much; with Nanbu's angle by 1.1 to 1.3 times; with the one angle of the cosine $1-s$ by 1.3 to 1.7 times. What the one pairing leaves is less than what Bird's scheme leaves by $0.12$ to $0.20$ times $\varepsilon$ with every angle, at the three longest times, where that difference stands clear of the scatter: the error of the first order step, of the size that Section 5 gives it ($0.16\,\varepsilon$, half the square of the rate times what is left), and of the sign opposite to the error of the gas.
- **How the angle is drawn counts for far more.** With every particle in one pair and pairs kept for a tenth of the time, the plasma's 0.411 is missed by 0.093 with the angle of Takizuka and Abe, by 0.062 with Nanbu's, by 0.024 with the one angle of the cosine $1-s$, and by 0.002 at the most, at every time, with the one angle made for the stress. That is forty times nearer than the angle of Takizuka and Abe at the least at this time and about twenty at the shorter ones, and nearly as near as the number that it is held against is known.
- **That last one is two errors that cancel, and not an order.** With the angle for the stress the gas of the time $\varepsilon$ is off by the slow pairs alone: Bird's scheme and H-DSMC miss by 0.016 at a tenth and by 0.4 of what they missed by at each halving, the order $4/3$. The one pairing takes away $0.17\,\varepsilon$ more, which at these times is about as much. On paper the one pairing is of the first order and the other two of the order $4/3$, so at short enough times Bird's scheme and H-DSMC are the nearer with this angle; from the time over 80 on, all three are within three errors of the number that they are held against, and the runs do not say.
- **No order above one is seen** with the angles of the papers. At each halving of $\varepsilon$ the error is 0.54 to 0.64 of what it was with the angles of Takizuka and Abe and of Nanbu, a slope of 0.6 to 0.9, and 0.5 to 0.6 of it with the one angle of the cosine $1-s$, but for the last halving, which the scatter blurs.

Before any of that, the first step of the scheme of every particle in one pair is held to its formula, (4) with the pairs of the gas at the start: all twenty numbers are within 2.1 of their errors of it.

## 7. What is not shown

- **A proof.** Sections 4 and 5 are expansions in $\varepsilon$ and one closed case. That the gas of the time $\varepsilon$ tends to the plasma at the first order, for the distribution as a whole, is the expectation of Bobylev and Nanbu and is proved only to the order one half (Bobylev and Potapenko).
- **Two kinds of particle.** Electrons and ions were not run. A pair of two kinds sees the first harmonic too, in the momentum and the energy that pass between the kinds, and one angle cannot be right for both harmonics: $\lambda_1=1-s$ and $\lambda_2=1-3s$ would give the cosine a variance below zero. The one angle of the cosine $1-s$ is the law that is right for the first.
- **Other quantities.** Test 19 looks at the stress. The fourth moment and whatever else sees the fourth harmonic is off by the first order with every law (Section 4).
- **A flow.** One cell, no fields. In a flow there is the error of taking flight and collisions in turn as well, as for a gas.
- **That the angle for the stress is new.** It was not found in the papers read. That is not the same as its not being known.

## What was read

In full: Wang, Lin, Caflisch, Cohen and Dimits (2008), as the preprint of their laboratory; Dimarco, Caflisch and Pareschi (2010); Medaglia, Pareschi and Zanella (2024); the preprint in Russian of Bobylev, Karpov and Potapenko (2012), which has the proof of the paper of 2013; Dimits and others (2013) and Rosin and others (2014), which are on test particles and not on pairs.

**Not opened:** Takizuka and Abe (1977), Nanbu (1997), Bobylev and Nanbu (2000), and the paper of Bobylev and Potapenko (2013) beyond its abstract. What this note says of them, the formulas of the angles among it, is from the papers above, which write them out, and each formula was checked against the others: the variance $s/2$ of Takizuka and Abe and the $s$ of Nanbu are one number, and both give (3).

## References

- T. Takizuka, H. Abe, A binary collision model for plasma simulation with a particle code, J. Comput. Phys. 25 (1977) 205.
- K. Nanbu, Theory of cumulative small-angle collisions in plasmas, Phys. Rev. E 55 (1997) 4642.
- A. V. Bobylev, K. Nanbu, Theory of collision algorithms for gases and plasmas based on the Boltzmann equation and the Landau-Fokker-Planck equation, Phys. Rev. E 61 (2000) 4576.
- C. Wang, T. Lin, R. Caflisch, B. I. Cohen, A. M. Dimits, Particle simulation of Coulomb collisions: comparing the methods of Takizuka and Abe and Nanbu, J. Comput. Phys. 227 (2008) 4308.
- G. Dimarco, R. Caflisch, L. Pareschi, Direct simulation Monte Carlo schemes for Coulomb interactions in plasmas, Commun. Appl. Ind. Math. 1 (2010) 72; arXiv:1010.0108.
- A. V. Bobylev, I. F. Potapenko, Monte Carlo methods and their analysis for Coulomb collisions in multicomponent plasmas, J. Comput. Phys. 246 (2013) 123.
- A. M. Dimits, B. I. Cohen, R. E. Caflisch, M. S. Rosin, L. F. Ricketson, Higher-order time integration of Coulomb collisions in a plasma using Langevin equations, J. Comput. Phys. (2013).
- M. S. Rosin, L. F. Ricketson, A. M. Dimits, R. E. Caflisch, B. I. Cohen, Multilevel Monte Carlo simulation of Coulomb collisions, J. Comput. Phys. (2014); arXiv:1310.3591.
- A. Medaglia, L. Pareschi, M. Zanella, on particle methods for the equation of Landau with uncertain data, arXiv:2306.07701 (2023).
- A. V. Bobylev, S. A. Karpov, I. F. Potapenko, preprint 26 of the Keldysh Institute of Applied Mathematics (2012), in Russian.
