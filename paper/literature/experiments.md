# Experimental and benchmark data for comparison

Numbers are in `data/`. Every CSV opens with comment lines (`#`) that say where the numbers come from.

Each number has one of four grades:

| Grade | Meaning |
|---|---|
| T | Tabulated in the source, copied from its table. |
| V | Recovered from a vector drawing. The position on the drawing is exact to about 0.001 unless the text says otherwise. Where the drawing is in a later paper, its authors had themselves read the older figure, and their error is not known. |
| R | Read for this file from a scanned figure. The error is stated. |
| F | Evaluated from a formula published in the source. |

Nothing has been filled in, averaged or smoothed unless the text says so.

Sections: 1 the argon shock, 2 velocity distributions, 3 calculations of the shock, 4 viscosity and force constants, 5 rotating cylinders, 6 a two-dimensional flow, 7 references.


## 1. The normal shock wave in argon

### The short answer

- **Best single profile (T): argon at Mach 8, Steinhilper 1972.** It is a printed table of 31 points with three decimals. The same thesis prints Monte Carlo profiles for a Lennard-Jones gas at the same Mach number.
- **Best thickness curve (V): Alsmeyer 1976, 11 Mach numbers from 1.55 to 9.02.** The original paper is behind a paywall and was not opened. Three later papers redrew his points, and they agree to 0.003, about 1 per cent. The error bar to use is 4 per cent of the value.
- **Best tabulated thickness (T): Linzer and Hornig 1963, 18 Mach numbers from 1.70 to 4.85.** It is an indirect optical method and lies about 10 per cent above the electron beam data.
- The 105 earlier points that Alsmeyer compiled scatter by about 10 to 15 per cent either way. Plot them as a band.
- **Warning 1.** The best calculation with the real force between argon atoms lies 3 to 8 per cent above Alsmeyer's points from Mach 1.74 up, so it makes the shock slightly too thin (Section 3). Expect the same from a correct scheme.
- **Warning 2.** A Lennard-Jones gas with the usual argon constants makes the shock thinner still, about 14 per cent at Mach 9. This is the force law and not the scheme (Sections 3 and 4).

### Definitions: these must match before anything is compared

**Mean free path.** All the argon shock sources opened here use the same one, the mean free path of a hard sphere gas with the same viscosity:

$$\lambda_1=\frac{16}{5}\sqrt{\frac{\gamma}{2\pi}}\,\frac{\mu_1}{\rho_1 a_1}=\frac{16}{5}\,\frac{\mu_1}{\rho_1\sqrt{2\pi R T_1}} .$$

Here 1 is the state ahead of the shock and $a$ is the speed of sound. The two forms are the same. They are printed in Schmidt 1969 (footnote, p. 366), Linzer and Hornig 1963 (p. 10), Barcelo 1971 (p. 22) and Steinhilper 1972 (eq. 1.4-7). arXiv:2106.16092 and arXiv:physics/0611275 use it when they plot Alsmeyer's data. That Alsmeyer's own paper uses it is therefore an inference. It was not read in the original.

**Trap 1: the variable hard sphere mean free path is shorter.** Bird's 1994 formula multiplies this $\lambda_1$ by $(7-2\omega)(5-2\omega)/24$. For $\omega=0.81$ this is 0.757. For $\omega=0.72$ it is 0.825. A thickness written in that mean free path must be converted first.

**Trap 2: a force cut at 2.5 sigma has no natural mean free path.** Compute $\mu_1$ of the simulated gas at $T_1$ and put it in the formula above. Do not count collisions.

**Trap 3: which viscosity at 300 K.** Schmidt states $\lambda_1=5.49$ cm at 300 K and 1 micron of mercury. This implies $\mu_1=22.94\ \mu$Pa s. The modern value is 22.68 (Section 4), so his $\lambda_1$ is 1 per cent too long and his $\lambda_1/\delta$ is 1 per cent too high. This is inside his error.

**Density thickness.** $\delta=(\rho_2-\rho_1)/\max|d\rho/dx|$, the maximum slope thickness. The quantity plotted is $\lambda_1/\delta$.

**Normalised density.** $R=(\rho-\rho_1)/(\rho_2-\rho_1)$, with $x=0$ where $R=0.5$ and $x$ growing downstream.

**Asymmetry.** $Q=\int_{-\infty}^{0}R\,dx\,\big/\int_{0}^{\infty}(1-R)\,dx$. A symmetric profile has $Q=1$. Printed in Schmidt 1969, p. 369.

**Upstream temperature.** Room temperature, 300 K, in all the shock tube work (Schmidt; Robben and Talbot say the same of Russell and Camac; Elizarova et al. 2005 say 300 K for Alsmeyer). Robben and Talbot used a wind tunnel, where the gas ahead of the shock is cold. Their argon points near Mach 3.4 and above are not at 300 K and should not be mixed in when the gas is not a power law gas.

### Reciprocal thickness

**Alsmeyer 1976**, electron beam absorption, shock tube. File `argon_shock_thickness_alsmeyer1976.csv`. Grade V, from three papers.

| Mach | $\lambda_1/\delta$ (A) | $\lambda_1/\delta$ (B) | $\lambda_1/\delta$ (C) | Error bar (C) |
|---|---|---|---|---|
| 1.55 | 0.1365 | 0.136 | 0.1368 | 0.0055 |
| 1.74 | 0.1757 | 0.176 | 0.1759 | 0.0070 |
| 2.07 | 0.2117 | 0.211 | 0.2122 | 0.0085 |
| 2.26 | 0.2359 | | 0.2354 | 0.0094 |
| 2.31 | 0.2297 | | | |
| 2.37 | 0.2405 | 0.241 | 0.2403 | 0.0096 |
| 3.42 | 0.2753 | 0.272 | 0.2751 | 0.0110 |
| 3.59 | 0.2749 | 0.274 | 0.2751 | 0.0110 |
| 3.81 | 0.2733 | 0.276 | 0.2734 | 0.0109 |
| 6.52 | 0.2522 | 0.254 | 0.2533 | 0.0101 |
| 9.02 | 0.2301 | 0.233 | 0.2307 | 0.0092 |

A is arXiv:2106.16092, Fig. 6. B is arXiv:physics/0611275, Fig. 10. C is Dias and Sharipov 2017, Fig. 3.

A and C agree to about 0.001. B differs in the third digit, so it looks like a separate reading. The Mach numbers are readings too. They differ by up to 0.03 between papers. Alsmeyer's abstract says 1.55 to 9, and the profiles are labelled 1.55, 2.05, 2.31, 3.38, 3.8, 6.5 and 9.

Dias and Sharipov draw an error bar of 4 per cent at every point. They do not say in the text where it comes from. Use 4 per cent as the error bar, and say that it is taken from them.

C also tests the mean free path. Dias and Sharipov plot $\ell/\delta$ with $\ell=\mu_1\sqrt{2RT_1}/p_1$, a length made from the viscosity. It was multiplied here by 0.9027 to give $\lambda_1/\delta$. The result matches A and B, so the three papers read his mean free path in the same way.

**Schmidt 1969**, electron beam, 17 inch shock tube at the California Institute of Technology. File `argon_shock_thickness_schmidt1969.csv`. Grade R, read from his Fig. 10, error 0.003 in $\lambda_1/\delta$. He states a worst case error of 4.6 per cent in $\lambda_1$ and 3.3 per cent in $\delta$. Means of the runs read:

| Mach | Runs read | Mean $\lambda_1/\delta$ | Scatter between runs (standard deviation) |
|---|---|---|---|
| 2.8 | 4 | 0.257 | 0.009 |
| 4.0 | 6 | 0.285 | 0.021 |
| 6.0 | 6 | 0.273 | 0.015 |
| 8.0 | 10 | 0.247 | 0.013 |

Markers overlap near Mach 6 and 8, so a few runs may be missing from these means.

**Linzer and Hornig 1963**, reflection of light from the shock front. File `argon_shock_thickness_linzer_hornig1963.csv`. Grade T, Tables 2a and 2b of the report. They did not measure a profile. They assumed the symmetric profile $\rho=\rho_1+(\rho_2-\rho_1)/(1+e^{-4x/L})$ and found the $L$ that gave the measured reflection. Eleven of the 18 points also use a calibration factor taken from a smooth curve.

**All earlier data as Alsmeyer compiled them.** File `argon_shock_thickness_earlier_experiments.csv`, 105 points, Mach 1.21 to 10.9. Grade V. The paper that redrew them names Linzer and Hornig, Camac, Schultz-Grunow and Frohn, Russell, Robben and Talbot, Schmidt, Rieutord and Garen et al., but does not say which point is whose.

**Robben and Talbot 1965**, electron beam fluorescence, wind tunnel, Mach 1.5 to 17.4. They plot $L^*/\delta$ with $L^*=\mu(T^*)/(\rho_1u_1)$ and $T^*=2T_0/(\gamma+1)$, not $\lambda_1/\delta$. Their Table I gives only the flow conditions. The thicknesses are only in their Fig. 4. No number was taken.

### Density profiles

**Argon, Mach 8, Steinhilper 1972.** File `shock_profiles_steinhilper1972.csv`. Grade T, his Table II. Electron beam, mean of 5 runs at 25 and 50 microns of mercury. Neon at Mach 6, and krypton and xenon at Mach 8, are in the same table. Around the centre:

| $x/\lambda_1$ | -3 | -2 | -1 | -0.5 | 0 | 0.5 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|---|---|
| $R$ | 0.062 | 0.133 | 0.266 | 0.372 | 0.500 | 0.624 | 0.735 | 0.892 | 0.962 |

Worked out here from the table: the steepest half step gives $\lambda_1/\delta=0.256$, a straight line through the five points nearest the centre gives 0.25, and $Q=1.15$. This agrees with Schmidt (0.247 and 1.151). Values reach 1.009 far downstream. This is the slow density rise behind every real shock tube shock, so compare only up to about $x/\lambda_1=4$.

**Lennard-Jones simulation of the same shock.** File `shock_profiles_lennard_jones_dsmc_steinhilper1972.csv`. Grade T, his Table V. Bird's method with each collision computed from the Lennard-Jones force, at $T^*=kT_1/\epsilon=1.20$, 1.56, 2.10 and 2.56. It is noisy, about 0.03, but it is the earliest direct comparison of this kind found. Argon at 300 K with $\epsilon/k=120$ K has $T^*=2.5$. His best fit to the measured argon profile was $\epsilon/k=138$ K and $\sigma=3.336$ angstrom.

**Argon at Mach 1.55, 2.05, 2.31, 3.38, 3.8, 6.5 and 9, Alsmeyer 1976.** File `argon_shock_profiles_alsmeyer1976.csv`. Grade V. 30 to 54 points at each Mach number. At Mach 9 there are two separate readings (A and B). They differ by 0.003 in $R$ on average and 0.009 at most. The slopes of these profiles agree with the thickness table to about 4 per cent. Their asymmetries agree with the asymmetry file to 0.04.

**Do not use the Mach 8 set in that file as Alsmeyer's.** The paper that redrew it calls it his. But his thickness plot has no Mach 8 point, its slope is 0.22 and not 0.25, and it differs from Steinhilper's table by up to 0.02. It is kept only so that nobody finds it later and trusts it.

**Argon at Mach 2.84, Torecki and Walenta.** File `argon_shock_profile_M2.84_torecki_walenta.csv`. Grade V, from arXiv:physics/0611275, Fig. 7, which credits a private communication. The points lie on a smooth, evenly spaced curve, so they look fitted and not raw.

**A check on grade V.** arXiv:physics/0611275 also redraws Steinhilper's Mach 8 profile. The 25 values recovered from its drawing are the same as his printed table to three decimals.

### Asymmetry

File `argon_shock_asymmetry.csv`. Grade V, two papers, which agree to 0.003.

| Alsmeyer, Mach | 1.48 | 1.75 | 2.06 | 2.29 | 2.31 | 2.40 | 3.42 | 3.69 | 3.93 | 6.61 | 9.01 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $Q$ | 0.925 | 0.947 | 0.955 | 0.984 | 0.999 | 0.992 | 1.014 | 1.041 | 1.047 | 1.120 | 1.145 |

| Schmidt, Mach | 2.84 | 4.02 | 6.01 | 8.00 |
|---|---|---|---|---|
| $Q$ | 1.013 | 1.022 | 1.082 | 1.151 |

$Q$ passes through 1 near Mach 2.5. It is the sharper test: a wrong model can give the right thickness with the wrong $Q$ (Schmidt 1969, p. 372).

### What could not be opened

- Alsmeyer 1976 itself: abstract only. His viscosity law, his error estimate and his exact mean free path were not seen. The exponent 0.72 is quoted from him by arXiv:physics/0611275.
- Alsmeyer's Karlsruhe thesis of 1974, which may hold tables: cited by others, no copy found.
- Macrossan and Lilley 2003, "Viscosity of argon at temperatures > 2000 K from measured shock thickness": search extract only. The open copy at core.ac.uk refused the request. The extract says that strong shocks fit $\delta=10.94$ times a shock length scale for a viscosity exponent of 0.72.
- Camac 1965, Russell 1965, Schultz-Grunow and Frohn 1965, Rieutord 1970, Garen et al.: not opened.

### Sources and how far each was read

| Source | Read |
|---|---|
| Schmidt 1969 | In full |
| Steinhilper 1972 | Partly: experiment, method and tables of Part I |
| Barcelo 1971 | Partly: method, results, definitions. Figures only, no tables of profiles |
| Linzer and Hornig 1963 (report AD0401664) | Partly: method and tables |
| Robben and Talbot 1965 (report AD0466304) | Partly: method, Table I, Fig. 4 |
| Dias and Sharipov 2017 | In full |
| Reddy and Dadzie 2021 (arXiv:2106.16092) | Partly: definitions and data figures |
| Greenshields and Reese 2007 (arXiv:physics/0611275) | Partly: definitions and data figures |
| Elizarova, Shirokov and Montero 2005 (arXiv:math-ph/0407069) | In full |
| Alsmeyer 1976 | Abstract only when this was written; read in full on 21 December 2026, for his waves in nitrogen (`nitrogen_shock_slope_alsmeyer1976.csv`, `nitrogen_shock_thickness_alsmeyer1976.csv`) |

## 2. Velocity distributions measured inside a shock

### The short answer

- **No measured distribution could be reached as numbers.** The original papers are closed. No later open paper that was opened redraws the distributions themselves.
- Two things from the same experiments can be used now. One is the density in the argon shock of Holtz and Muntz. The other is the density and the two temperatures in the helium shock of Muntz and Harnett.
- The helium shock is the better test of the two. The gap between the temperature along the flow and the temperature across it is the simplest summary of a distorted distribution.

### What was measured

| Experiment | Gas | Mach | $T_1$ | What | Reachable here |
|---|---|---|---|---|---|
| Muntz and Harnett 1969 | Helium | 1.59 | 160 K | Velocity distributions, density, and temperature along and across the flow | Density, $T_\parallel$ and $T_\perp$ (V) |
| Holtz and Muntz 1983 | Argon | 7.18 | 16 K | Velocity distributions, and density | Density (V) |
| Pham-Van-Diep, Erwin and Muntz 1989 | Helium | 25 (quoted by arXiv:2611.31996) | not seen | Velocity distributions | Nothing |
| Harnett and Muntz 1972 | Argon and helium mixtures | not seen | not seen | Velocity distributions | Nothing |

The abstract of the 1989 paper says it is the first direct observation of two peaks in the distribution inside a shock. This was seen through a search, not in the paper.

The positions in the shock at which the distributions were taken were not found for any of these papers.

### Helium, Mach 1.59

File `helium_shock_M1.59_160K_muntz_harnett1969.csv`. Grade V, from arXiv:2602.13601, Fig. 6.

Columns: `quantity` (`density_normalised`, `T_parallel_K`, `T_perpendicular_K`), `x_mm`, `value`.

Conditions, as that paper prints them: $T_1=160$ K, $n_1=2.8899\times10^{21}$ m$^{-3}$, $u_1=1184.87$ m/s.

**Do not copy the downstream temperature from that paper.** Its Table 1 prints 244.92 K. The shock relations give 254.5 K, and its own figure levels off at 255 K.

An erratum to the 1969 paper was published in 1970. It was not opened. Look at it before these numbers are used in print.

### Argon, Mach 7.18 at 16 K

File `argon_shock_density_M7.18_16K_holtz_muntz1983.csv`. Grade V, from arXiv:2411.13423, Fig. 3.

Columns: `x_mm`, `rho_normalised`.

Conditions, as two later papers print them: Mach 7.183, $T_1=16$ K, $n_1=1.144\times10^{21}$ m$^{-3}$. The shock relations give $T_2=272$ K.

The measured densities scatter. At $x=0$ they run from 0.431 to 0.517. The test is therefore weak for density alone.

The position in millimetres is not original. The later paper turned a dimensionless position into metres with a length of $4.35\times10^{-4}$ m. Divide `x_mm` by 0.435 to undo this.

The gas is at 16 K upstream. A Lennard-Jones gas has $kT_1/\epsilon=0.13$ there, so the attraction controls the collisions. A force cut at 2.5 sigma should be checked at this temperature before it is trusted.

### What could not be opened

- Muntz and Harnett 1969 and its erratum, Harnett and Muntz 1972, Holtz and Muntz 1983 (publisher: AIP).
- Pham-Van-Diep, Erwin and Muntz 1989 (publisher: AAAS).
- Matsumoto and Koura 1991, "Comparison of velocity distribution functions in an argon shock wave between experiments and Monte Carlo calculations for Lennard-Jones potential". By its title this is the closest earlier work to the planned comparison. It should be obtained from a library.
- Erwin, Pham-Van-Diep and Muntz 1991. It is cited by others as the detailed check of the simulation method against these experiments.
- Vilquin, Boudet and Kellay 2016. It is said to fit the measured argon and helium distributions. The open archive copies refused the request.

### Computed distributions

arXiv:2611.20302 gives distributions from a simulation of variable hard spheres with $\omega=0.5$, 0.81 and 1, at Mach 2 to 25. Its repository holds codes and summaries. The raw distributions are sent only on request.

### Sources and how far each was read

| Source | Read |
|---|---|
| Daultry Ball, MacArt and Sirignano (arXiv:2411.13423) | Partly: shock sections and figures |
| Shoja Sani, Roohi and Stefanov (arXiv:2602.13601) | Partly: shock sections and figures |
| Roohi (arXiv:2611.20302) | Partly: tables and definitions |
| Muntz and Harnett 1969, Harnett and Muntz 1972, Holtz and Muntz 1983, Pham-Van-Diep et al. 1989, Matsumoto and Koura 1991, Erwin et al. 1991, Vilquin et al. 2016 | Not opened, citation only |

## 3. Calculations of the same shock

### The short answer

- **Best reference for real argon: Dias and Sharipov 2017.** It uses the force between argon atoms found from quantum mechanics, with nothing fitted to experiment. The stated accuracy is 0.5 per cent.
- **Best reference to check code: hard spheres.** Two independent sources agree to 0.4 per cent from Mach 2 to 10.
- **Best like-for-like test of a Lennard-Jones gas: Daultry Ball et al.** Each collision is followed along its path, with $\epsilon/k=119.18$ K, $\sigma=3.42$ angstrom and a cut at 4 sigma.
- A Lennard-Jones gas and real argon are not the same gas in a strong shock. Show both, and say so.

### Reciprocal thickness, $\lambda_1/\delta$

File `argon_shock_thickness_calculations.csv`. Columns: `mach`, `lambda1_over_delta`, `model`, `source`, `grade`, `note`. Every value is in the same form as Section 1, with the same $\lambda_1$.

| Mach | Real argon force (V) | Hard spheres (T) | Hard spheres (V) | Lennard-Jones, Boltzmann equation (V) | Viscosity exponent 0.72 (V) |
|---|---|---|---|---|---|
| 2 | 0.2223 | 0.2604 | 0.2594 | 0.2225 | 0.2238 |
| 3 | 0.2782 | 0.3621 | 0.3620 | 0.2745 | 0.2744 |
| 4 | 0.2873 | | 0.4048 | 0.2804 | 0.2725 |
| 5 | 0.2833 | 0.4253 | 0.4255 | 0.2724 | 0.2650 |
| 6 | 0.2749 | | 0.4373 | 0.2605 | 0.2497 |
| 7 | 0.2654 | | 0.4441 | 0.2545 | 0.2320 |
| 8 | 0.2563 | 0.4486 | 0.4492 | 0.2465 | 0.2239 |
| 9 | 0.2468 | | 0.4521 | 0.2385 | |
| 10 | 0.2385 | 0.4543 | 0.4543 | 0.2325 | |

Columns 2, 4 and 5 are from Dias and Sharipov 2017, Fig. 3. The Lennard-Jones points there are those of Dodulad and Tcheremissine 2013. Column 3 is from Roohi, arXiv:2611.31996. Column 6 is Lumpkin and Chapman, as redrawn in arXiv:2106.16092. Its Mach numbers are within 0.02 of those shown.

### Real argon against the experiment

The calculated curve was read between its points at the Mach number of each measurement.

| Mach | Alsmeyer | Real argon force | Calculation above experiment by |
|---|---|---|---|
| 1.55 | 0.1365 | 0.155 | 14 per cent |
| 1.74 | 0.1757 | 0.188 | 7 |
| 2.07 | 0.2117 | 0.229 | 8 |
| 2.26 | 0.2359 | 0.245 | 4 |
| 2.31 | 0.2297 | 0.249 | 8 |
| 2.37 | 0.2405 | 0.253 | 5 |
| 3.42 | 0.2753 | 0.285 | 3 |
| 3.59 | 0.2749 | 0.286 | 4 |
| 3.81 | 0.2733 | 0.287 | 5 |
| 6.52 | 0.2522 | 0.270 | 7 |
| 9.02 | 0.2301 | 0.247 | 7 |

Against the data of the California Institute of Technology the gap is smaller. It is 6 per cent at Mach 2.8, 1 at Mach 4, 1 at Mach 6, and 3 to 4 at Mach 8.

**What this means.** The calculation is always on the same side. A correct scheme with the correct force will give a shock a few per cent thinner than Alsmeyer's. The cause was not found. Two possible causes are the viscosity he used for $\lambda_1$ and the slow density rise behind the shock in a tube.

### A Lennard-Jones gas against the experiment

Slopes were worked out here from the recovered curves, by a smooth fit between $R=0.2$ and 0.8. The error is about 3 per cent for the simulation and 5 per cent for molecular dynamics.

| Mach | Alsmeyer | Lennard-Jones, path followed (119.18 K, 3.42 angstrom) | Lennard-Jones, molecular dynamics | Real argon force |
|---|---|---|---|---|
| 1.55 | 0.1365 | | 0.147 | 0.155 |
| 2.05 | 0.2117 | 0.229 | | 0.227 |
| 3.8 | 0.2733 | 0.292 | | 0.287 |
| 5 | | | 0.273 | 0.283 |
| 6.5 | 0.2522 | 0.278 | | 0.270 |
| 9 | 0.2301 | 0.263 | 0.269 | 0.247 |

- At Mach 9 the Lennard-Jones shock is about 14 per cent thinner than the measured one. It is about 7 per cent thinner than the shock with the real force.
- The authors report the same thing, and put it down to the force law.
- Section 4 shows why. With these constants the Lennard-Jones gas is about 10 per cent less viscous than argon at the temperature behind a Mach 9 shock.
- Steinhilper's fit to the measured argon shock at Mach 8 was $\epsilon/k=138$ K and $\sigma=3.336$ angstrom. These constants are closer to argon when hot.

**An open conflict.** The Lennard-Jones points of Dodulad and Tcheremissine (0.2385 at Mach 9) lie about 10 per cent below the path-followed simulation and the molecular dynamics (0.263 and 0.269). Their constants for argon were not seen, and the reason was not found. Do not use them alone as the Lennard-Jones reference.

### Profiles

**Real argon and hard spheres, Mach 1.1, 2, 4 and 10.** File `argon_shock_profiles_ab_initio_dias_sharipov2017.csv`. Grade V. Columns: `mach`, `model` (`ab_initio_argon`, `hard_sphere`), `quantity` (`density`, `temperature`), `x_over_lambda1`, `value_normalised`.

- The drawings are small. The error is about 0.005 in value.
- The slopes of the recovered density curves match the printed thickness to 0.5 per cent at Mach 2, 4 and 10.
- The temperature curves do not share the origin of the density curves. Use them for their shape and peak only.

**Lennard-Jones argon, Mach 1.55 to 9 at 300 K, and Mach 7.18 at 16 K.** File `argon_shock_profiles_lennard_jones_dms_md.csv`. Grade V. Columns: `mach`, `T1_K`, `rho1_kg_m3`, `method` (`trajectory_dsmc`, `md`), `quantity` (`density`, `temperature`), `x_m`, `x_over_lambda1`, `value_normalised`. Here density and temperature share one origin.

**Bird's method in Alsmeyer's paper, Mach 1.55, 2.05, 3.8 and 9.** File `argon_shock_profiles_bird_dsmc_in_alsmeyer1976.csv`. Grade V. Columns: `mach`, `quantity`, `x_over_lambda1`, `normalised_value`. The gas repels with a power law whose viscosity exponent is 0.72.

### Numbers other than thickness

**Temperature peak.** The total temperature rises slightly above $T_2$ before it settles.

| Gas | Mach | Peak above $T_2$, as a share of $T_2$ | Grade |
|---|---|---|---|
| Hard spheres (Roohi, arXiv:2611.31996) | 5 | 0.40 per cent | T |
| Hard spheres (same) | 10 | 0.97 per cent | T |
| Real argon (Dias and Sharipov) | 10 | about 1.1 per cent, error 0.5 | V |
| Lennard-Jones (Daultry Ball et al.) | 6.5 and 9 | about 1.1 per cent, error 0.3 | V |

The last two rows are shares of $T_2-T_1$. At these Mach numbers the difference is below 0.1 per cent of $T_2$.

**Temperature along the flow over temperature across it, largest value in the shock.** File `shock_vhs_dsmc_thickness_anisotropy_roohi2026.csv`, grade T, from Table 6 of arXiv:2611.20302. Columns: `viscosity_exponent`, `mach`, `delta_over_l1`, `max_Tparallel_over_Tperpendicular`, `lambda1_over_delta`.

| Mach | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| $\omega=0.5$ | 1.38 | 1.77 | 2.04 | 2.25 | 2.40 | 2.61 | 2.75 |
| $\omega=0.81$ | 1.37 | 1.75 | 2.00 | 2.19 | 2.32 | 2.51 | 2.62 |
| $\omega=1$ | 1.37 | 1.73 | 1.98 | 2.15 | 2.28 | 2.45 | 2.56 |

Use these to about 5 per cent. The thickness in the same table is printed with one decimal, and for hard spheres it is about 5 per cent above the same author's accurate value.

**Distance between the temperature front and the density front.** This is the distance between the two midpoints. The temperature rises first.

| Mach | 1.5 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| Distance over $\lambda_1$, exponent 0.72 | 1.48 | 1.53 | 1.78 | 2.06 | 2.29 | 2.52 | 2.75 | 2.92 |

File `argon_shock_temperature_density_separation_dsmc.csv`, grade V, columns `mach` and `separation_over_lambda1`.

The Lennard-Jones curves above give 1.42 at Mach 1.55, 1.51 at 2.05, 1.90 at 3.8, 2.07 at 5, 2.26 at 6.5 and 2.47 at 9. These were worked out here. Molecular dynamics gives 1.42, 2.07 and 2.51 at Mach 1.55, 5 and 9. The two methods agree to 2 per cent, so this is a good check.

**Asymmetry $Q$ of the density.** Worked out here from the Lennard-Jones curves: 1.02 at Mach 2.05, 1.15 at 3.8, 1.14 at 6.5 and 1.18 at 9, error about 0.04. The measured values are 0.96, about 1.04, 1.12 and 1.15 (Section 1).

### The named benchmarks, one by one

| Work | What is known here | Read |
|---|---|---|
| Bird 1994, book | Not opened | No |
| Valentini and Schwartzentruber 2009 | Molecular dynamics with a Lennard-Jones force. The abstract says the inverse thickness reproduces experiment, and that it agrees closely with variable hard spheres from 300 to 8000 K | Abstract only |
| Schwartzentruber and Valentini 2009, conference paper | Its points at Mach 1.55, 5 and 9 are in the Lennard-Jones file | Through arXiv:2411.13423 |
| Salomons and Mareschal 1992 | By its title, a test of the Burnett equations in strong shocks | Citation only |
| Koura and Matsumoto 1991 and 1992 | Variable soft sphere constants for the Lennard-Jones force and for air | Citation only |
| Matsumoto and Koura 1991 | See Section 2 | Citation only |
| Daultry Ball et al. | Curves recovered, see above | Partly |
| Ohwada 1993 | Boltzmann equation for hard spheres. Printed tables at Mach 2 and 3, with three decimals. arXiv:2611.31996 matches them to about 0.0007 of the jump, and cites a second report with a table at Mach 1.1. His unit of length is $(\sqrt{\pi}/2)\,\ell_0$ | Through arXiv:2611.31996 |
| Sharipov and Dias 2017 to 2020 | Real forces. By their titles: planar shocks (2017), helium and neon (2019), heavy noble gases (2020) | Search results only |
| Hicks, Yen and Reilly 1972 | Boltzmann equation for hard spheres at eight Mach numbers, 1.1 to 10 | Abstract only |
| Dodulad and Tcheremissine 2013 | See above | Through Dias and Sharipov |

Ohwada's tables are worth getting from a library. They are the cleanest check of a code.

### Unit conversions used here

- Dias and Sharipov: $\ell=\mu_1\sqrt{2RT_1}/p_1$, so $\lambda_1=0.9027\,\ell$.
- Roohi, variable hard spheres: $\ell_1=\mu_1\sqrt{RT_1}/p_1$, so $\lambda_1=1.2766\,\ell_1$.
- Roohi, hard spheres: $\lambda_{HS}=1/(\sqrt2\,\pi d^2n_1)$, so $\lambda_1=1.016\,\lambda_{HS}$. The 1.016 is the exact hard sphere viscosity over its first approximation.

A worked case: at Mach 8 Roohi gives $\delta=2.265\,\lambda_{HS}$. Then $\lambda_1/\delta=1.016/2.265=0.4486$.

## 4. Viscosity of dilute argon, and Lennard-Jones constants

### The short answer

- **Use the 2025 reference correlation of Sotiriadou, Antoniadis, Assael and Huber.** It covers 84 to 10000 K. The stated uncertainty is 0.12 per cent at 95 per cent confidence. The paper is open.
- At 300 K it gives 22.684 micropascal seconds.
- The usual Lennard-Jones constants, $\epsilon/k=119.8$ K and $\sigma=3.405$ angstrom, are 2 per cent high at 300 K, 2 per cent low at 1000 K, 4 per cent low at 2000 K and 9 per cent low at 8000 K.
- Cutting the force at 2.5 sigma changes the viscosity by only 0.3 per cent at 300 K and less when hotter. The cut is not the problem. The shape of the force is.

### The numbers

File `argon_dilute_viscosity.csv`. All values are in micropascal seconds, in the limit of zero density.

| $T$ (K) | Reference 2025 (F) | Hanley 1973 (T) | LJ 119.8 K, 3.405 | LJ 138 K, 3.336 | LJ 143.78 K, 3.3237 |
|---|---|---|---|---|---|
| 100 | 8.132 | 8.18 | 8.31 | 8.03 | 7.91 |
| 150 | 12.080 | 12.14 | 12.51 | 12.16 | 12.00 |
| 200 | 15.867 | 15.96 | 16.36 | 16.08 | 15.91 |
| 300 | 22.684 | 22.88 | 23.06 | 22.97 | 22.83 |
| 400 | 28.628 | 28.90 | 28.78 | 28.91 | 28.80 |
| 500 | 33.940 | 34.26 | 33.87 | 34.18 | 34.11 |
| 600 | 38.797 | 39.13 | 38.51 | 38.99 | 38.94 |
| 800 | 47.567 | 47.85 | 46.84 | 47.61 | 47.60 |
| 1000 | 55.483 | 55.64 | 54.30 | 55.30 | 55.34 |
| 1500 | 73.039 | 72.67 | 70.75 | 72.15 | 72.24 |
| 2000 | 88.658 | 87.57 | 85.26 | 86.98 | 87.09 |
| 5000 | 165.466 | | 154.33 | 157.46 | 157.68 |
| 8000 | 229.843 | | 209.23 | 213.47 | 213.76 |

Columns in the file: `T_K`; `eta_reference`; `eta_hanley1973`; `eta_lj_a` (119.8 K, 3.405); `eta_lj_b` (138, 3.336); `eta_lj_c` (143.78, 3.3237); `eta_lj_d` (124.9, 3.41). The file has 38 temperatures from 84 to 10000 K.

**How the reference column was made.** Equation 2 of the paper was evaluated here:

$$\eta_0(T)=22.5666\,\exp\!\Big[\sum_{i=1}^{12}a_i\,\big(\ln(T/298.15)\big)^i\Big].$$

The constants $a_1$ to $a_{12}$ are 0.8395115, -0.1062564, 0.01065796, 0.01879809, -0.008881774, -9.613779e-5, 0.001404406, -4.321739e-4, -2.544782e-5, 4.398471e-5, -9.997908e-6 and 7.753453e-7. The check value printed in the paper, 22.6840 at 300 K, is reproduced.

**How the Lennard-Jones columns were made.** They use the first Chapman-Enskog approximation and the collision integral of Neufeld, Janzen and Aziz 1972. The integral was checked here against a direct calculation and agrees to 0.1 per cent. Higher approximations add up to about 0.7 per cent.

**Hanley 1973** is an older standard. Its stated error is 1 per cent up to 1000 K and 1.75 per cent above. It agrees with the reference to 1.2 per cent everywhere.

### What the cut at 2.5 sigma does

Worked out here by direct integration, for a force that is zero beyond 2.5 sigma:

| $T$ (K), with $\epsilon/k=119.8$ K | 150 | 200 | 300 | 500 | 1000 and above |
|---|---|---|---|---|---|
| Viscosity of the cut gas over the full gas | 1.006 | 1.005 | 1.003 | 1.002 | 1.001 or less |

So $\mu_1$ at 300 K for the cut gas is 23.13 micropascal seconds with $\epsilon/k=119.8$ K and $\sigma=3.405$ angstrom. The full gas gives 23.06 and real argon 22.68. Use the value of the simulated gas in $\lambda_1$.

### Why this matters for the shock

Behind a Mach 9 shock that starts at 300 K the temperature is 7856 K. What sets the thickness in units of $\lambda_1$ is how much the viscosity grows from 300 K to there.

| Gas | Growth of viscosity, over that of real argon |
|---|---|
| LJ 119.8 K, 3.405 | 0.896 |
| LJ 138 K, 3.336 | 0.918 |
| LJ 143.78 K, 3.3237 | 0.925 |

The usual constants lose 10 per cent. The other two sets lose about 8 per cent. Neither removes the problem. Up to about Mach 4 (1760 K) all three are within 6 per cent.

For variable hard spheres, the exponent that joins 300 K to $T_2$ in real argon is 0.77 at Mach 2, 0.71 at Mach 5, and 0.705 at Mach 8 and 9. The common $\omega=0.81$ is fitted near room temperature and makes a strong shock too thick.

### Lennard-Jones constants for argon

| $\epsilon/k$ (K) | $\sigma$ (angstrom) | Fitted to | Source |
|---|---|---|---|
| 119.8 | 3.405 | Widely used, for dense argon | Seen second hand only, original not traced |
| 119.18 | 3.42 | Not stated in what was read | Used by Daultry Ball et al. |
| 124 | 3.418 | Not stated in what was read | Used by Shoja Sani et al. |
| 124.9 | 3.41 | Viscosity, 100 to 2000 K | Hanley 1966, Table II |
| 119 | 3.41 | See the source | Whalley and Schneider, quoted by Steinhilper |
| 116 | 3.465 | See the source | Hirschfelder, quoted by Steinhilper |
| 119 | 3.45 | See the source | Konowalow, quoted by Steinhilper |
| 138 | 3.336 | Measured shock at Mach 8 | Steinhilper 1972 |
| 143.78 | 3.3237 | Viscosity, 90 to 2200 K | Weaver and Alexeenko 2015 |
| 116.79 | 3.3952 | Liquid and vapour | Rutkai et al. 2017 |
| 137.90 | 3.3916 | Liquid and vapour, force cut at 2.5 sigma and shifted | Rutkai et al. 2017 |

**Suggestion.** To compare with other Lennard-Jones work, keep 119.8 K and 3.405, or use 119.18 K and 3.42 to match Daultry Ball et al. To compare with the argon experiment, use 143.78 K and 3.3237 or 138 K and 3.336. State which, and state that the first choice makes the shock too thin.

The last row is fitted for a force cut at 2.5 sigma. It is fitted to the liquid, and its viscosity is 2 per cent low at 300 K and 5 per cent low at 2000 K. It is not the best choice for a gas.

The Weaver and Alexeenko constants were read from an open table by the same group whose row labels are pictures. Check the row against the journal before printing.

### Sources and how far each was read

| Source | Read |
|---|---|
| Sotiriadou et al. 2025 | Partly: correlation, tables, check values |
| Hanley 1973 | Partly: Table 3 |
| Hanley 1966 (NBS Technical Note 333) | Partly: Table II |
| Rutkai et al. 2017 | Partly: table of constants |
| Weaver and Alexeenko 2015 | Table only, from the group's open page |
| Vogel et al. 2010, Neufeld et al. 1972 | Citation only |
| Lemmon and Jacobsen 2004 | Search extract only |

## 5. Rotating cylinders in a rarefied gas

### The short answer

- **No measured torque could be reached as numbers.** The sources that hold it are closed, or exist only in print.
- **What can be used: the start of Taylor vortices measured by Kuhlthau in 1960.** Three points were recovered from a later paper. Twelve simulation points for the same geometry come with them.
- A 2013 paper on rotating cylinders says itself that torque data are scarce. This was seen in a search extract only.

### Start of Taylor vortices

File `taylor_couette_onset_kuhlthau1960.csv`. Grade V, from Manela and Frankel 2007, Fig. 2. Columns: `kind` (`experiment_kuhlthau1960`, `dsmc_manela_frankel2007`), `mach`, `critical_kn`.

| Kuhlthau, Mach | 0.84 | 1.01 | 1.18 |
|---|---|---|---|
| Critical Knudsen number | 0.0077 | 0.0087 | 0.0091 |

| Simulation, Mach | 1 | 1.5 | 2 | 3 | 3.5 | 4 | 4.5 | 5 | 7 | 9 | 11 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Critical Knudsen number | 0.0080 | 0.0115 | 0.0140 | 0.0166 | 0.0172 | 0.0171 | 0.0167 | 0.0163 | 0.0140 | 0.0115 | 0.0100 | 0.0085 |

Vortices are present below the critical Knudsen number and absent above it.

**Conditions.**

- The inner cylinder turns and the outer one is at rest.
- The outer radius is 1.12 times the inner radius.
- Kuhlthau used dry air. He saw the start as a sharp rise of the torque on the outer cylinder.
- The simulation used a Maxwell gas, walls that scatter diffusely, and a length along the axis of two gap widths.

**Definitions.**

- The Mach number is the speed of the inner wall over the speed of sound at the wall temperature.
- The Knudsen number is the mean free path at the mean density and the wall temperature, over the gap width.
- The mean free path is the variable hard sphere one for a Maxwell gas, so $Kn=\sqrt{10/(3\pi)}\,Ma/Re$. In terms of the $\lambda_1$ of Section 1 it is shorter by $(7-2\omega)(5-2\omega)/24=0.625$ with $\omega=1$.

**Cautions.**

- Three experimental points are few, and no error was given in what was read.
- Air is not a single atom gas.
- To compare argon with these points, match the Mach and Reynolds numbers first. Then work out the Knudsen number.

### What is known about the other sources

| Work | What it has | Read |
|---|---|---|
| Alofs and Springer 1971 | Argon, inner cylinder turning at about Mach 1, Knudsen number 0.04 to 1.07. Density profiles by electron beam. Drag and heat transfer were measured to find how the walls scatter. The abstract says the Navier-Stokes equations hold below Knudsen number 0.05 and the Burnett equations to 0.2 | Abstract only |
| Riechelmann and Nanbu 1993 | Simulation of the vortices. Manela and Frankel say it agrees closely with Kuhlthau | Citation only |
| Stefanov and Cercignani 1993 | Simulation, hard spheres, outer radius twice the inner | Through Manela and Frankel |
| Dongari et al. 2013 | Effect of curvature between rotating cylinders | Search extract only |
| Yoshida and Aoki 2006 | Stability of the flow from kinetic theory | Citation only |
| Manela and Frankel 2007 | Stability theory and simulation. Source of the points above | Partly |

**Alofs and Springer 1971 is the one to get from a library.** It is argon, it is the geometry already computed, and its density profiles need no torque.

### What could not be opened

- Kuhlthau 1960, in a printed conference volume.
- Alofs and Springer 1971. The repository of the University of Michigan refused the request.
- Riechelmann and Nanbu 1993, Stefanov and Cercignani 1993, Dongari et al. 2013, Yoshida and Aoki 2006.

## 6. One two-dimensional flow

### Recommendation

**Argon at Mach 10 over a circular cylinder, after Lofthouse 2008.** Start with the case labelled $Kn=0.05$. Then run 0.01.

The reasons:

- The gas is argon, and the free stream is simple.
- It gives strong pictures: a bow shock, a hot layer in front, and a thin wake.
- Forces and heating are printed in tables. Surface curves could be recovered from vector drawings.
- The thesis is open. Its 0.01 case has been repeated by at least three other groups.
- The signal is far above the noise, so few samples are needed.

**The weakness: it is simulation and not experiment.** The shock wave of Section 1 carries the comparison with experiment. This flow carries the two-dimensional check.

### Conditions

| | Mach 10 | Mach 25 |
|---|---|---|
| Gas | argon | argon |
| Cylinder diameter | 0.3048 m (12 inches) | same |
| Free stream speed | 2624 m/s | 6585 m/s |
| Free stream temperature | 200 K | 200 K |
| Wall temperature | 500 K | 1500 K |
| Wall | diffuse, fully accommodating | same |
| Molecules | variable hard spheres, $\omega=0.734$, $d=3.595\times10^{-10}$ m at 1000 K | same |

| Label $Kn$ | Number density (m$^{-3}$) | Density (kg/m$^3$) |
|---|---|---|
| 0.002 | $2.124\times10^{21}$ | $1.408\times10^{-4}$ |
| 0.01 | $4.247\times10^{20}$ | $2.818\times10^{-5}$ |
| 0.05 | $8.494\times10^{19}$ | $5.636\times10^{-6}$ |
| 0.25 | $1.699\times10^{19}$ | $1.127\times10^{-6}$ |

**Match the number density, not the Knudsen number.** The label is a hard sphere value based on the diameter of the cylinder. It is reproduced here with $d=4.17\times10^{-10}$ m and not with the diameter in the table above.

### The numbers

**Totals.** File `cylinder_argon_lofthouse2008.csv`. Grade T, Tables 4.1 to 4.4. Columns: `mach`, `kn_label`, `n_inf_m3`, `rho_inf_kg_m3`, `U_inf_m_s`, `T_wall_K`, `drag_N_per_m`, `peak_heat_kW_m2`, `C_D`. The last column was worked out here.

| Mach 10, $Kn$ | Drag (N per metre) | Peak heating (kW/m$^2$) | $C_D$ |
|---|---|---|---|
| 0.002 | 187.6 | 89.80 | 1.270 |
| 0.01 | 40.02 | 39.13 | 1.353 |
| 0.05 | 8.866 | 15.85 | 1.499 |
| 0.25 | 2.092 | 5.926 | 1.769 |

Drag is for the whole cylinder, both halves. Peak heating is the mean over the first degree from the stagnation point.

**Surface curves at $Kn=0.01$, 0.05 and 0.25.** File `cylinder_argon_M10_surface_lofthouse2008.csv`. Grade V, Figs. 4.14, 4.16 and 4.18. Columns: `kn_label`, `quantity` (`C_P`, `C_F`, `C_H`), `angle_deg`, `value`. The angle starts at the stagnation point.

- $C_P=(p-p_\infty)/(\tfrac12\rho_\infty U_\infty^2)$
- $C_F=\tau/(\tfrac12\rho_\infty U_\infty^2)$
- $C_H=q/(\tfrac12\rho_\infty U_\infty^3)$

**Check of the recovered curves.** Adding pressure and friction around the cylinder gives a drag of 39.73, 8.836 and 2.077 N per metre. The tables say 40.02, 8.866 and 2.092. The agreement is better than 1 per cent. Friction is 8, 13.5 and 20.5 per cent of the drag.

**Other groups, $Kn=0.01$.** These are from Table 1 of Sabouri, Zakeri and Ebrahimi, arXiv:2407.01589. Their free stream speed is 2634.1 m/s, slightly higher.

| | Drag (N per metre) | Peak heating (kW/m$^2$) |
|---|---|---|
| Lofthouse 2008 | 40.02 | 39.13 |
| SPARTA, run by Sabouri et al. | 39.8 | 38.60 |
| Lo et al., quoted there | 39.89 | 38.66 |
| Goshayeshi et al., quoted there | not given | about 38 |

So codes differ by about 0.6 per cent in drag and 1.4 to 3 per cent in heating. Do not expect better agreement than this.

**Fields.** Fig. 4.8 shows density, Fig. 4.10 temperature and Fig. 4.12 the temperature on the line to the stagnation point. The density and temperature fields are pictures and not curves, so no numbers were taken from them.

### What it costs

Table 4.5 of the thesis, Mach 10:

| $Kn$ | Cells | Particles | Steps |
|---|---|---|---|
| 0.25 | 24,452 | 8.2 million | 290,000 |
| 0.05 | 18,818 | 7.1 million | 430,000 |
| 0.01 | 68,497 | 26.8 million | 430,000 |

### Which force law to use

The printed numbers are for variable hard spheres with $\omega=0.734$. Compare them with variable hard spheres first. A Lennard-Jones run is a second, separate picture. arXiv:2602.13601 shows Lennard-Jones against variable hard spheres for a Mach 10 argon cylinder, so this has a precedent.

### The choices not taken

| Flow | For | Against |
|---|---|---|
| Lid driven cavity (Naris and Valougeorgis 2005; John, Gu and Emerson 2010) | Simple box, clear vortex | The lid is slow, so noise is heavy. The first paper solves a linearised model equation. Both papers are closed |
| Flat plate with experiment (Lofthouse 2008, chapter 6) | Measured velocity profiles exist | The gas is nitrogen, which needs rotation. The inflow is uneven. No table of the measured values was seen |

### Sources and how far each was read

| Source | Read |
|---|---|
| Lofthouse 2008, thesis | Partly: chapter 4, and the start of chapter 6 |
| Lofthouse, Boyd and Wright 2007 | Citation only |
| Sabouri, Zakeri and Ebrahimi 2024 (arXiv:2407.01589) | Partly: cylinder section |
| Roohi and Shoja-Sani 2026 (arXiv:2605.17099) | Partly: set-up. Same cylinder, $Kn$ 0.01 to 1, argon and nitrogen |
| Naris and Valougeorgis 2005, John, Gu and Emerson 2010 | Citation only |

## 7. References

Every entry whose note says "checked" was compared with the record of its DOI at Crossref, or with the title page of the document itself. The others carry the word UNVERIFIED.

```bibtex
% ---- Argon shock, experiments ----
@article{Alsmeyer1976, author={Alsmeyer, H.}, title={Density profiles in argon and nitrogen shock waves measured by the absorption of an electron beam}, journal={Journal of Fluid Mechanics}, volume={74}, number={3}, pages={497--513}, year={1976}, doi={10.1017/S0022112076001912}, note={checked; abstract only read}}
@article{Schmidt1969, author={Schmidt, B.}, title={Electron beam density measurements in shock waves in argon}, journal={Journal of Fluid Mechanics}, volume={39}, number={2}, pages={361--373}, year={1969}, doi={10.1017/S0022112069002229}, note={checked; read in full}}
@phdthesis{Steinhilper1972, author={Steinhilper, Eric Anthony}, title={Electron Beam Measurements of the Shock Wave Structure. Part I. The Inference of Intermolecular Potentials from Shock Wave Experiments. Part II. The Influence of Accommodation on Reflecting Shock Waves}, school={California Institute of Technology}, year={1972}, doi={10.7907/AWTA-PA12}, note={checked; read partly}}
@phdthesis{Barcelo1971, author={Barcelo, Brian Thomas}, title={Electron Beam Measurements of the Shock Wave Structure. Part I. Determination of the Interaction Potential of the Noble Gases from Shock Wave Structure Experiments. Part II. Feasibility of a Modified Electron Beam Densitometer Technique to Measure Diffusive Separation in Shock Waves in Helium-Argon Mixtures}, school={California Institute of Technology}, year={1971}, doi={10.7907/QH9Z-BH10}, note={checked; read partly}}
@article{LinzerHornig1963, author={Linzer, M. and Hornig, D. F.}, title={Structure of Shock Fronts in Argon and Nitrogen}, journal={The Physics of Fluids}, volume={6}, number={12}, pages={1661--1668}, year={1963}, doi={10.1063/1.1711007}, note={checked; the numbers are from the report AD0401664 of April 1963, read partly}}
@article{RobbenTalbot1966, author={Robben, F. and Talbot, L.}, title={Measurement of Shock Wave Thickness by the Electron Beam Fluorescence Method}, journal={The Physics of Fluids}, volume={9}, number={4}, pages={633--643}, year={1966}, doi={10.1063/1.1761728}, note={checked; the report AD0466304 of 1965 was read partly}}
@article{MacrossanLilley2003, author={Macrossan, Michael N. and Lilley, Charles R.}, title={Viscosity of argon at temperatures $>$2000 {K} from measured shock thickness}, journal={Physics of Fluids}, volume={15}, number={11}, pages={3452--3457}, year={2003}, doi={10.1063/1.1616556}, note={checked; search extract only}}

% ---- Papers that redraw the argon data ----
@article{ReddyDadzie2021, author={Reddy, Lakshminarayana M. H. and Dadzie, S. Kokou}, title={Effects of molecular diffusivity on shock-wave structures in monatomic gases}, journal={Physical Review E}, volume={104}, number={3}, pages={035111}, year={2021}, doi={10.1103/PhysRevE.104.035111}, note={checked; arXiv:2106.16092 read partly}}
@article{GreenshieldsReese2007, author={Greenshields, Christopher J. and Reese, Jason M.}, title={The structure of shock waves as a test of {Brenner's} modifications to the {Navier--Stokes} equations}, journal={Journal of Fluid Mechanics}, volume={580}, pages={407--429}, year={2007}, doi={10.1017/S0022112007005575}, note={checked; arXiv:physics/0611275 read partly}}
@article{Elizarova2005, author={Elizarova, Tatiana G. and Shirokov, Ivan A. and Montero, Salvador}, title={Numerical simulation of shock-wave structure for argon and helium}, journal={Physics of Fluids}, volume={17}, number={6}, pages={068101}, year={2005}, doi={10.1063/1.1921267}, note={checked; arXiv:math-ph/0407069 read in full}}

% ---- Velocity distributions ----
@article{MuntzHarnett1969, author={Muntz, E. P. and Harnett, L. N.}, title={Molecular Velocity Distribution Function Measurements in a Normal Shock Wave}, journal={The Physics of Fluids}, volume={12}, number={10}, pages={2027--2035}, year={1969}, doi={10.1063/1.1692308}, note={checked; not read. Erratum: 13(12), 3067--3068, 1970, doi 10.1063/1.1692912}}
@article{HarnettMuntz1972, author={Harnett, L. N. and Muntz, E. P.}, title={Experimental Investigation of Normal Shock Wave Velocity Distribution Functions in Mixtures of Argon and Helium}, journal={The Physics of Fluids}, volume={15}, number={4}, pages={565--572}, year={1972}, doi={10.1063/1.1693949}, note={checked; not read}}
@article{HoltzMuntz1983, author={Holtz, T. and Muntz, E. P.}, title={Molecular velocity distribution functions in an argon normal shock wave at {Mach} number 7}, journal={The Physics of Fluids}, volume={26}, number={9}, pages={2425--2436}, year={1983}, doi={10.1063/1.864428}, note={checked; not read}}
@article{PhamVanDiep1989, author={Pham-Van-Diep, G. and Erwin, D. and Muntz, E. P.}, title={Nonequilibrium Molecular Motion in a Hypersonic Shock Wave}, journal={Science}, volume={245}, number={4918}, pages={624--626}, year={1989}, doi={10.1126/science.245.4918.624}, note={checked; not read}}
@article{Erwin1991, author={Erwin, Daniel A. and Pham-Van-Diep, Gerald C. and Muntz, E. Phillip}, title={Nonequilibrium gas flows. {I}: A detailed validation of {Monte Carlo} direct simulation for monatomic gases}, journal={Physics of Fluids A: Fluid Dynamics}, volume={3}, number={4}, pages={697--705}, year={1991}, doi={10.1063/1.858075}, note={checked; not read}}
@article{MatsumotoKoura1991, author={Matsumoto, Hiroaki and Koura, Katsuhisa}, title={Comparison of velocity distribution functions in an argon shock wave between experiments and {Monte Carlo} calculations for {Lennard-Jones} potential}, journal={Physics of Fluids A: Fluid Dynamics}, volume={3}, number={12}, pages={3038--3045}, year={1991}, doi={10.1063/1.857848}, note={checked; not read}}
@article{Vilquin2016, author={Vilquin, A. and Boudet, J. F. and Kellay, H.}, title={Structure of velocity distributions in shock waves in granular gases with extension to molecular gases}, journal={Physical Review E}, volume={94}, number={2}, pages={022905}, year={2016}, doi={10.1103/PhysRevE.94.022905}, note={checked; not read}}
@misc{RoohiPopulation2026, author={Roohi, Ehsan}, title={Population structure of the velocity distribution in normal shock waves: {Gaussian} representations, {Mach}-number similarity, and prediction}, year={2026}, howpublished={arXiv:2611.20302}, note={checked; read partly}}
@misc{ShojaSani2026, author={Shoja Sani, Ahmad and Roohi, Ehsan and Stefanov, Stefan}, title={Resolving Cryogenic and Hypersonic Rarefied Flows via Deep Learning-Accelerated {Lennard-Jones} {DSMC}}, year={2026}, howpublished={arXiv:2602.13601}, note={checked; read partly}}

% ---- Calculations of the shock ----
@inproceedings{DiasSharipov2017, author={Dias, Fernanda C. and Sharipov, Felix}, title={Ab initio simulation of normal shock waves in argon}, booktitle={Proceeding Series of the Brazilian Society of Computational and Applied Mathematics}, volume={5}, number={1}, pages={010256}, year={2017}, doi={10.5540/03.2017.005.01.0256}, note={checked; read in full}}
@article{SharipovDias2017, author={Sharipov, Felix and Dias, Fernanda C.}, title={Ab initio simulation of planar shock waves}, journal={Computers \& Fluids}, volume={150}, pages={115--122}, year={2017}, doi={10.1016/j.compfluid.2017.04.002}, note={checked; not read}}
@article{SharipovDias2019, author={Sharipov, Felix and Dias, Fernanda C.}, title={Temperature dependence of shock wave structure in helium and neon}, journal={Physics of Fluids}, volume={31}, number={3}, pages={037109}, year={2019}, doi={10.1063/1.5088556}, note={checked; not read}}
@article{DiasSharipov2020, author={Dias, F. C. and Sharipov, F.}, title={The structure of shock waves propagating through heavy noble gases: temperature dependence}, journal={Shock Waves}, volume={31}, number={6}, pages={609--617}, year={2021}, doi={10.1007/s00193-020-00965-w}, note={checked; not read. First online 2020}}
@article{DaultryBall2026, author={Daultry Ball, Nicholas and MacArt, Jonathan F. and Sirignano, Justin}, title={Online optimisation of machine learning collision models to accelerate direct molecular simulation of rarefied gas flows}, journal={Journal of Computational Physics}, volume={549}, pages={114601}, year={2026}, doi={10.1016/j.jcp.2025.114601}, note={checked; arXiv:2411.13423 (2024) read partly}}
@inproceedings{SchwartzentruberValentini2009, author={Schwartzentruber, Thomas and Valentini, Paolo}, title={Molecular Dynamics Simulations of Normal Shocks in Dilute Gases}, booktitle={41st AIAA Thermophysics Conference}, year={2009}, doi={10.2514/6.2009-3602}, note={checked; not read}}
@article{ValentiniSchwartzentruber2009, author={Valentini, Paolo and Schwartzentruber, Thomas E.}, title={Large-scale molecular dynamics simulations of normal shock waves in dilute argon}, journal={Physics of Fluids}, volume={21}, number={6}, pages={066101}, year={2009}, doi={10.1063/1.3149866}, note={checked; abstract only}}
@article{SalomonsMareschal1992, author={Salomons, E. and Mareschal, M.}, title={Usefulness of the {Burnett} description of strong shock waves}, journal={Physical Review Letters}, volume={69}, number={2}, pages={269--272}, year={1992}, doi={10.1103/PhysRevLett.69.269}, note={checked; not read}}
@article{KouraMatsumoto1991, author={Koura, Katsuhisa and Matsumoto, Hiroaki}, title={Variable soft sphere molecular model for inverse-power-law or {Lennard-Jones} potential}, journal={Physics of Fluids A: Fluid Dynamics}, volume={3}, number={10}, pages={2459--2465}, year={1991}, doi={10.1063/1.858184}, note={checked; not read}}
@article{KouraMatsumoto1992, author={Koura, Katsuhisa and Matsumoto, Hiroaki}, title={Variable soft sphere molecular model for air species}, journal={Physics of Fluids A: Fluid Dynamics}, volume={4}, number={5}, pages={1083--1085}, year={1992}, doi={10.1063/1.858262}, note={checked; not read}}
@article{Ohwada1993, author={Ohwada, Taku}, title={Structure of normal shock waves: Direct numerical analysis of the {Boltzmann} equation for hard-sphere molecules}, journal={Physics of Fluids A: Fluid Dynamics}, volume={5}, number={1}, pages={217--234}, year={1993}, doi={10.1063/1.858777}, note={checked; not read}}
@misc{RoohiHardSphere2026, author={Roohi, Ehsan}, title={Physics-informed neural networks for strong normal shocks in kinetic relaxation models and the hard-sphere {Boltzmann} equation}, year={2026}, howpublished={arXiv:2611.31996}, note={checked; read partly}}
@article{DoduladTcheremissine2013, author={Dodulad, O. I. and Tcheremissine, F. G.}, title={Computation of a shock wave structure in monatomic gas with accuracy control}, journal={Computational Mathematics and Mathematical Physics}, volume={53}, number={6}, pages={827--844}, year={2013}, doi={10.1134/S0965542513060055}, note={checked; not read}}
@article{LumpkinChapman1992, author={Lumpkin, III, Forrest E. and Chapman, Dean R.}, title={Accuracy of the {Burnett} equations for hypersonic real gas flows}, journal={Journal of Thermophysics and Heat Transfer}, volume={6}, number={3}, pages={419--425}, year={1992}, doi={10.2514/3.377}, note={checked; not read. arXiv:2106.16092 names it as the source of its simulation points}}
@article{HicksYenReilly1972, author={Hicks, Bruce L. and Yen, Shee-Mang and Reilly, Barbara J.}, title={The internal structure of shock waves}, journal={Journal of Fluid Mechanics}, volume={53}, number={1}, pages={85--111}, year={1972}, doi={10.1017/S0022112072000059}, note={checked; abstract only}}
@misc{SolovchukSheu2011, author={Solovchuk, Maxim A. and Sheu, Tony W. H.}, title={Prediction of shock structure using the bimodal distribution function}, year={2011}, howpublished={arXiv:1101.0188}, note={checked on its title page; read partly. Source of the Maxwell gas rows in the thickness file}}
@book{Bird1994, author={Bird, G. A.}, title={Molecular Gas Dynamics and the Direct Simulation of Gas Flows}, publisher={Oxford University Press}, address={Oxford}, year={1994}, doi={10.1093/oso/9780198561958.001.0001}, note={checked; not read}}

% ---- Viscosity and force constants ----
@article{Sotiriadou2025, author={Sotiriadou, Sofia G. and Antoniadis, Konstantinos D. and Assael, Marc J. and Huber, Marcia L.}, title={Reference Correlation of the Viscosity of Argon}, journal={International Journal of Thermophysics}, volume={46}, number={9}, pages={133}, year={2025}, doi={10.1007/s10765-025-03603-8}, note={checked; read partly}}
@article{Vogel2010, author={Vogel, Eckhard and J{\"a}ger, Benjamin and Hellmann, Robert and Bich, Eckard}, title={Ab initio pair potential energy curve for the argon atom pair and thermophysical properties for the dilute argon gas. {II}. {Thermophysical} properties for low-density argon}, journal={Molecular Physics}, volume={108}, number={24}, pages={3335--3352}, year={2010}, doi={10.1080/00268976.2010.507557}, note={checked; not read}}
@article{Hanley1973, author={Hanley, H. J. M.}, title={The Viscosity and Thermal Conductivity Coefficients of Dilute Argon, Krypton, and Xenon}, journal={Journal of Physical and Chemical Reference Data}, volume={2}, number={3}, pages={619--642}, year={1973}, doi={10.1063/1.3253128}, note={checked; read partly}}
@techreport{Hanley1966, author={Hanley, H. J. M.}, title={The Viscosity and Thermal Conductivity Coefficients of Dilute Argon Between 100 and 2000 {K}}, institution={National Bureau of Standards}, number={Technical Note 333}, year={1966}, note={checked on its title page; read partly}}
@article{WeaverAlexeenko2015, author={Weaver, Andrew B. and Alexeenko, Alina A.}, title={Revised Variable Soft Sphere and {Lennard-Jones} Model Parameters for Eight Common Gases up to 2200 {K}}, journal={Journal of Physical and Chemical Reference Data}, volume={44}, number={2}, pages={023103}, year={2015}, doi={10.1063/1.4921245}, note={checked; table only}}
@article{Rutkai2017, author={Rutkai, G{\'a}bor and Thol, Monika and Span, Roland and Vrabec, Jadran}, title={How well does the {Lennard-Jones} potential represent the thermodynamic properties of noble gases?}, journal={Molecular Physics}, volume={115}, number={9--12}, pages={1104--1121}, year={2017}, doi={10.1080/00268976.2016.1246760}, note={checked; read partly. First online 2016}}
@article{Neufeld1972, author={Neufeld, Philip D. and Janzen, A. R. and Aziz, R. A.}, title={Empirical Equations to Calculate 16 of the Transport Collision Integrals $\Omega^{(l,s)*}$ for the {Lennard-Jones} (12-6) Potential}, journal={The Journal of Chemical Physics}, volume={57}, number={3}, pages={1100--1102}, year={1972}, doi={10.1063/1.1678363}, note={checked; not read}}

% ---- Rotating cylinders ----
@incollection{Kuhlthau1960, author={Kuhlthau, A. R.}, title={Recent low-density experiments using cylinder techniques}, booktitle={Rarefied Gas Dynamics}, editor={Devienne, F. M.}, publisher={Pergamon}, pages={192--200}, year={1960}, note={from the reference list of Manela and Frankel: UNVERIFIED; not read}}
@article{ManelaFrankel2007, author={Manela, A. and Frankel, I.}, title={On the compressible {Taylor--Couette} problem}, journal={Journal of Fluid Mechanics}, volume={588}, pages={59--74}, year={2007}, doi={10.1017/S0022112007007422}, note={checked; read partly}}
@article{AlofsSpringer1971, author={Alofs, Darryl J. and Springer, George S.}, title={Cylindrical {Couette} Flow Experiments in the Transition Regime}, journal={The Physics of Fluids}, volume={14}, number={2}, pages={298--305}, year={1971}, doi={10.1063/1.1693428}, note={checked; abstract only}}
@article{RiechelmannNanbu1993, author={Riechelmann, Dirk and Nanbu, Kenichi}, title={{Monte Carlo} direct simulation of the {Taylor} instability in rarefied gas}, journal={Physics of Fluids A: Fluid Dynamics}, volume={5}, number={11}, pages={2585--2587}, year={1993}, doi={10.1063/1.858775}, note={checked; not read}}
@article{StefanovCercignani1993, author={Stefanov, Stefan and Cercignani, Carlo}, title={{Monte Carlo} simulation of the {Taylor--Couette} flow of a rarefied gas}, journal={Journal of Fluid Mechanics}, volume={256}, pages={199--213}, year={1993}, doi={10.1017/S0022112093002769}, note={checked; not read}}
@article{Dongari2013, author={Dongari, Nishanth and White, Craig and Scanlon, Thomas J. and Zhang, Yonghao and Reese, Jason M.}, title={Effects of curvature on rarefied gas flows between rotating concentric cylinders}, journal={Physics of Fluids}, volume={25}, number={5}, pages={052003}, year={2013}, doi={10.1063/1.4807072}, note={checked; search extract only}}
@article{YoshidaAoki2006, author={Yoshida, Hiroaki and Aoki, Kazuo}, title={Linear stability of the cylindrical {Couette} flow of a rarefied gas}, journal={Physical Review E}, volume={73}, number={2}, pages={021201}, year={2006}, doi={10.1103/PhysRevE.73.021201}, note={checked; not read}}

% ---- Two-dimensional flow ----
@phdthesis{Lofthouse2008, author={Lofthouse, Andrew J.}, title={Nonequilibrium Hypersonic Aerothermodynamics Using the Direct Simulation {Monte Carlo} and {Navier-Stokes} Models}, school={University of Michigan}, year={2008}, note={checked on its title page; read partly}}
@article{Lofthouse2007, author={Lofthouse, Andrew J. and Boyd, Iain D. and Wright, Michael J.}, title={Effects of continuum breakdown on hypersonic aerothermodynamics}, journal={Physics of Fluids}, volume={19}, number={2}, pages={027105}, year={2007}, doi={10.1063/1.2710289}, note={checked; not read}}
@article{Sabouri2024, author={Sabouri, Moslem and Zakeri, Ramin and Ebrahimi, Amin}, title={Improving computational efficiency in {DSMC} simulations of vacuum gas dynamics with a fixed number of particles per cell}, journal={Physica Scripta}, volume={99}, number={8}, pages={085213}, year={2024}, doi={10.1088/1402-4896/ad5a46}, note={checked; arXiv:2407.01589 read partly}}
@misc{RoohiShojaSani2026, author={Roohi, Ehsan and Shoja-Sani, Ahmad}, title={Rarefaction-induced inflation and similarity breakdown of hypersonic bow shocks over a circular cylinder}, year={2026}, howpublished={arXiv:2605.17099}, note={checked on its title page; read partly}}
@article{NarisValougeorgis2005, author={Naris, Stergios and Valougeorgis, Dimitris}, title={The driven cavity flow over the whole range of the {Knudsen} number}, journal={Physics of Fluids}, volume={17}, number={9}, pages={097106}, year={2005}, doi={10.1063/1.2047549}, note={checked; not read}}
@article{JohnGuEmerson2010, author={John, Benzi and Gu, Xiao-Jun and Emerson, David R.}, title={Investigation of Heat and Mass Transfer in a Lid-Driven Cavity Under Nonequilibrium Flow Conditions}, journal={Numerical Heat Transfer, Part B: Fundamentals}, volume={58}, number={5}, pages={287--303}, year={2010}, doi={10.1080/10407790.2010.528737}, note={checked; not read}}
```
