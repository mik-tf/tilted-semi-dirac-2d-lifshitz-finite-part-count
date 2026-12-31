---
title: "Nonresonant bound-state counting near critical linear-axis tilt in a two-dimensional massive semi-Dirac cone"
description: "A plain-language introduction to how tilting a two-dimensional massive semi-Dirac cone along its linear dispersion axis produces an anomalous 5/2 coupling scale and a nonresonant one-dimensional square-root rule for upper-gap bound states."
author: "Michaël Perreault"
date: "2026-12-31"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Nonresonant linear-tilt edge counting"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** In certain two-dimensional crystals, electrons move like relativistic particles along one direction and like ordinary massive particles along the perpendicular direction. When a tilt along the linear axis shrinks the energy gap toward zero leaving a fraction $s$ of the original gap width, a bounded nonnegative attractive well of finite extent and positive integral with well strength $v = g s^{5/2}$ (for fixed factor $g > 0$) traps discrete bound states inside the narrowing gap for sufficiently small $s$. Because the two directions bend differently, this characteristic coupling scale shrinks as $s^{5/2}$, and counting how many upper-gap bound states appear whenever $1/g$ avoids the threshold spectrum (away from resonances) reduces to a one-dimensional square-root rule. This introduction accompanies the research paper *Anomalous Lifshitz Scaling and Nonresonant One-Dimensional Finite-Part Edge Counting for Two-Dimensional Linear-Tilt Massive Semi-Dirac Fermions*.

**Keywords.** Semi-Dirac fermions; Lifshitz transition; tilted cone; bound states; counting rule.

**MSC 2020.** 35P20 (primary); 81Q10, 47A55, 47B07 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25837404](https://doi.org/10.5281/zenodo.25837404). This text is licensed under CC BY 4.0.*

# A cone that bends two ways {#sec.cone}

In graphene, electrons obey a symmetric cone of allowed energies: their energy grows linearly with momentum in every direction. In a semi-Dirac crystal (Banerjee et al. [Ban09]), that symmetry breaks. Along one direction, say $y$, the energy rises linearly like $k_y$. Along the perpendicular direction $x$, the energy is much flatter near the bottom, rising quadratically as $k_x^2$.

When a mass parameter $D > 0$ opens an energy gap between positive and negative energies, no free electron can sit inside the gap $(-D, D)$. Adding an attractive potential well $-v U(x, y) I$, with coupling strength $v > 0$, bounded nonnegative profile $U \ge 0$, and two-component identity matrix $I$, can trap discrete states in the gap.

# Tilting until the gap closes {#sec.tilt}

Now tilt the energy cone along the linear direction $y$ by adding the common term $t k_y$ to both bands, with $|t| < 1$. One side of the upper band rises faster while the other flattens, and the lower band shifts identically, so the free gap shrinks to $(-D s, D s)$, where $s := \sqrt{1 - t^2}$ becomes small near the critical Lifshitz transition (Volovik [Vol17]). Write $H_0$ for the tilted Hamiltonian without the well; the Birman-Schwinger operator $K_E := U^{1/2}(H_0 - E I)^{-1} U^{1/2}$ measures the free response at trial energy $E$ weighted on both sides by the well. For bounded nonnegative wells of finite extent and positive integral in this small-$s$ regime with $g := v / s^{5/2} > 0$, a trial energy $E = D s - z s^3$ ($z > 0$) near the upper gap edge is a bound-state energy when $K_E$ has eigenvalue $1/v$, or equivalently when $s^{5/2} K_E$ has eigenvalue $1/g$ (tested at $1/g = 1/12$ for $g = 12$). Figure 1 shows the eigenvalues of $T_z^{(4)}$, the one-dimensional operator obtained in the fixed-$z$ limit after removing the oscillating phase (equation (6) of the research paper), and compares its excited channels against those of the finite-part operator $Q R Q$ obtained by compressing the finite edge remainder $R$ with the orthogonal projection $Q$ removing the dominant spatial profile, where $\lambda_j(A)$ denotes the $j$th largest positive eigenvalue of $A$ counting multiplicity.

![Left: free energy bands along the linear momentum $k_y$ at $k_x = 0$ for mass $D = 1$, comparing zero tilt (dotted) against $t = 0.88$ (solid) with the open gap $(-D s, D s)$ shaded. Right: Birman-Schwinger bound-state test showing the top three eigenvalues of $T_z^{(4)}$ for the unit square well ($U = 1$ on the unit square, $0$ outside) at $D = 1$ versus normalized gap distance $z := (D s - E)/s^3$; the rank-one ground channel grows proportionally to $z^{-1/4}$ near the upper edge while the remaining two excited channels settle onto nearly flat finite limits $\lambda_1(Q R Q)$ and $\lambda_2(Q R Q)$ of $Q R Q$.\label{fig:intro_tilt}](figures/fig1_tilt_and_channels.png){width=88%}

<!-- audio-description
Figure 1 shows two panels. Left: energy E versus momentum ky for t = 0 (dotted) and t = 0.88 (solid blue), highlighting the green shaded gap (-Ds, Ds). Right: log-log curves of the top three channels of T_z^{(4)} on the unit square against normalized gap distance z, showing the orange ground channel growing proportionally to z^{-1/4} and the second and third channels staying nearly flat around 0.103 and 0.041 relative to the dashed threshold at 1/12.
-->

Along the direction $y$, the bottom of the upper band slides out to large momentum $k_y = -t D / s$. At the same time, the $x$ direction stays quartic inside the squared dispersion ($k_x^4$ rather than $k_x^2$). This mismatch changes the characteristic coupling scale needed for bound states.

# Why the coupling scale is five halves {#sec.scaling}

In the unnormalized Birman-Schwinger kernel after the momentum change of variables near $E = D s - z s^3$ ($z > 0$), momentum along $x$ scales like $s^{1/2}$ rather than $s$. Combining the Jacobian factor $s^{1/2}$, the numerator factor $s^{-1}$, and the denominator factor $s^{-2}$ produces a net growth factor $s^{-5/2}$ ($s^{1/2} \cdot s^{-1} \cdot s^{-2} = s^{-5/2}$), so multiplying by $s^{5/2}$ after removing the oscillating phase yields the finite fixed-$z$ limit built from $T_z^{(4)}$. Balancing this $s^{-5/2}$ kernel growth against $v$ forces the anomalous characteristic coupling scale
$$v = g s^{5/2}$$
with fixed $g > 0$. For any bounded nonnegative potential of finite extent and strictly positive total integral, discrete bound states appear inside the upper half $(0, D s)$ of the gap at this $s^{5/2}$ scale, whereas the lower half $(-D s, 0]$ remains completely empty for all sufficiently small $s > 0$.

# One divergent channel and a square-root rule {#sec.rule}

Because the $x$ direction spreads wide while the $y$ direction stays localized along the potential support, the two-dimensional problem compresses to an effective one-dimensional problem along $y$, governed by the integrated profile $W_y(y) = \int U(x, y)\,dx$ and $h(y) = \sqrt{W_y(y)}$.

As the energy approaches the upper gap edge $D s$ ($z \to 0^+$), a single Birman-Schwinger eigenvalue aligned with $h(y)$ diverges algebraically like $z^{-1/4}$ and produces one bound state for every positive $g$. Once that divergent mode is factored out, the remainder is governed by the bounded one-dimensional integral operator $R$ with kernel
$$R(y, y') = -D \, h(y) \sqrt{\frac{|y - y'|}{\pi}} \, h(y').$$
Letting $Q$ denote the orthogonal projection onto functions orthogonal to $h$ in $L^2(\mathbb{R}_y)$ and applying $Q$ on both sides yields the compact finite-part operator $Q R Q$ on $h^\perp$. Each positive eigenvalue of $Q R Q$ strictly above $1/g$ contributes one extra bound state in $(0, D s)$. Away from exact resonances (whenever $1/g$ is not an eigenvalue of $Q R Q$), the total count is simply one plus the number of eigenvalues of $Q R Q$ exceeding $1/g$.

On a unit square potential well ($D = 1$, $U = \mathbf{1}_{[0, 1]^2}$), elementary integrals show that every eigenvalue of $Q R Q$ is strictly smaller than $1$, so at $g = 1$ there is exactly $1$ trapped state in $(0, s)$ and none in $(-s, 0]$. In contrast, consider the unit-norm sign-changing wave equal to $+1$ on $0 \le y < 1/2$ and $-1$ on $1/2 \le y \le 1$. For this unit wave, the average of $Q R Q$ against the wave (its Rayleigh quotient) exceeds $1/12$, so the largest eigenvalue of $Q R Q$ exceeds $1/12$, while the sum of the squared eigenvalues (the squared Hilbert-Schmidt norm of $Q R Q$) is strictly less than $2/144$, so no remaining eigenvalue can reach $1/12$. Thus for sufficiently small positive $s$, the upper half $(0, s)$ of the open gap $(-s, s)$ contains exactly two states at $g = 12$.

# Scope {#sec.scope}

The counting law requires a strictly positive mass $D > 0$, subcritical tilt $|t| < 1$ approaching $|t| = 1$, and a bounded nonnegative potential of finite spatial extent and positive integral. Exact resonance values where $1/g$ coincides with an eigenvalue of $Q R Q$, as well as unbounded or sign-changing potentials, lie outside the scope of the theorem.

# How the proof is checked {#sec.check}

The full proofs appear in the research paper. Independently, Lean 4 verifies the algebra, spin projections, Schur inertia bounds, and unit-square rational inequalities without `sorry`, while C99 checks the rational brackets and Python illustrates convergence on sampled grids.

# Concluding remarks {#sec.conclusion}

For sufficiently small $s > 0$ and nonresonant couplings ($1/g \notin \sigma(Q R Q)$), tilting an anisotropic massive semi-Dirac cone along its linear axis compresses a two-dimensional bound-state problem into a one-dimensional square-root operator on the orthogonal complement of $h = \sqrt{W_y}$. Once the single $z^{-1/4}$ Birman-Schwinger ground channel is factored out, counting the remaining discrete upper-gap states reduces to counting eigenvalues of an explicit finite-part integral kernel.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to M. Klaus and B. Simon, whose work on coupling thresholds in *Coupling constant thresholds in nonrelativistic quantum mechanics. I. Short-range two-body case* inspired the method we use to separate the divergent channel and count the remaining bound states.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google) and ChatGPT (OpenAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Anomalous Lifshitz Scaling and Nonresonant One-Dimensional Finite-Part Edge Counting for Two-Dimensional Linear-Tilt Massive Semi-Dirac Fermions*, Michaël Perreault. Research paper, version 1.0, 2026-12-30 (in the same archive as this text).

# References {#sec.refs .unnumbered}

**[Ban09]** S. Banerjee, R. R. P. Singh, V. Pardo, W. E. Pickett, *Tight-binding modeling and low-energy behavior of the semi-Dirac point*, Phys. Rev. Lett. **103** (2009), 016402, doi:10.1103/PhysRevLett.103.016402.

**[Vol17]** G. E. Volovik, *Topological Lifshitz transitions*, Low Temp. Phys. **43** (2017), no. 1, 47-55, doi:10.1063/1.4974185.
