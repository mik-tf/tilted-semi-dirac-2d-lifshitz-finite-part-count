---
title: "Anomalous Lifshitz Scaling and Nonresonant One-Dimensional Finite-Part Edge Counting for Two-Dimensional Linear-Tilt Massive Semi-Dirac Fermions"
description: "For 2D tilted massive semi-Dirac fermions near critical linear-axis tilt, coupling scaling g s^(5/2) yields a z^(-1/4) rank-1 channel, uniform remainder convergence to R, and upper-gap eigenvalue count 1 + n_{>1/g}(Q R Q) away from sigma(Q R Q), certified on the unit square for g=1 (1) and g=12 (2)."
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
header_title: "Tilted 2D semi-Dirac Lifshitz edge counting"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We determine the discrete eigenvalue count inside the open spectral gap $(-D s, D s)$ of the two-dimensional tilted massive semi-Dirac operator $H(t, v) = H_0 - v U(x, y) I$, with free operator $H_0 = t(-i\partial_y)I + (-i\partial_x)^2 \sigma_x + (-i\partial_y)\sigma_y + D \sigma_z$ on $L^2(\mathbb{R}^2; \mathbb{C}^2)$, mass $D > 0$, gap parameter $s := \sqrt{1 - t^2} \to 0^+$, and bounded compactly supported $U \ge 0$ with $\int_{\mathbb{R}^2} U > 0$. Here the $k_x^4$ dispersion selects the scaling $v = g s^{5/2}$ ($g > 0$). For each fixed $z > 0$, let $M_{s, E}$ multiply by $e^{i (t E / s^2) y}$ along $E = D s - z s^3$; rescaling $(k_x, k_y)$ makes the conjugated Birman-Schwinger operator $s^{5/2} M_{s, E} K_E M_{s, E}^*$ (with $K_E := U^{1/2}(H_0 - E)^{-1} U^{1/2}$) converge in norm to $(J T_z^{(4)} J^*) \otimes P_-$ as $t \to +1^-$ and to $(J T_z^{(4)} J^*) \otimes P_+$ as $t \to -1^+$ ($P_\mp := (I \mp \sigma_y)/2$, partial isometry $J$, 1D quartic-Yukawa operator $T_z^{(4)}$ on $L^2(\mathbb{R}_y)$). Subtracting the rank-one $z^{-1/4}$ channel along $h = \sqrt{\int U(x, \cdot)\,dx}$ gives uniform convergence down to $z = 0$ toward the embedded remainder $R_z$ tensored with $P_-$ ($t \to +1^-$) or $P_+$ ($t \to -1^+$); its edge limit $R(y, y') = -D h(y)\sqrt{|y - y'|/\pi}\,h(y')$ compresses by projection $Q$ onto $h^\perp$ to $Q R Q$. When $1/g \notin \sigma(Q R Q)$, block Schur inertia gives upper-gap count $1 + n_{> 1/g}(Q R Q)$ (one plus eigenvalues above $1/g$, with multiplicity) for small $s > 0$, leaving $(-D s, 0]$ empty; for $D = 1$, $U = \mathbf{1}_{[0, 1]^2}$, exact counts $1$ ($g = 1$) and $2$ ($g = 12$) hold.

**Keywords.** Semi-Dirac fermions, Lifshitz transition, tilted Dirac cone, Birman-Schwinger principle, spectral gap counting, Schur complement.

**MSC 2020.** 35P20 (primary); 81Q10, 47A55, 47B07 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25837404](https://doi.org/10.5281/zenodo.25837404). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## The operator and scaling regime {#sec.problem}

Semi-Dirac quasiparticles combine quadratic dispersion along one momentum axis with linear relativistic dispersion along the orthogonal axis, arising in oxide heterostructures and layered systems (Banerjee et al. [Ban09]). When a tilt term along the linear axis drives the free band energies $\lambda_\pm(k_x, k_y) = t k_y \pm \sqrt{k_x^4 + k_y^2 + D^2}$ (with mass $D > 0$) from an elliptic Type-I phase toward an overtilted Type-II phase (Volovik [Vol17]) as $s := \sqrt{1 - t^2} \to 0^+$, the open spectral gap width $2 D s$ shrinks linearly in $s$ while the squared band energy relative to the tilt, $(\lambda_\pm - t k_y)^2 = k_x^4 + k_y^2 + D^2$, retains $k_x^4$. The purpose of this paper is to establish the eventual discrete eigenvalue count inside the closing gap for every nonresonant coupling $g > 0$ (meaning $1/g$ avoids the spectrum $\sigma(Q R Q)$ defined below) in this anisotropic Lifshitz limit.

On the Hilbert space $\mathcal{H} := L^2(\mathbb{R}^2; \mathbb{C}^2)$, consider the self-adjoint tilted massive semi-Dirac Hamiltonian
$$H(t, v) := t(-i\partial_y)I + (-i\partial_x)^2 \sigma_x + (-i\partial_y)\sigma_y + D \sigma_z - v U(x, y) I, \tag{1}$$
where $D > 0$ is the mass parameter, $t \in (-1, 1)$ is the subcritical tilt along the linear direction $y$, $v > 0$ is the coupling strength, and $\sigma_x, \sigma_y, \sigma_z$ are the standard Pauli matrices
$$\sigma_x = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad \sigma_y = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}, \qquad \sigma_z = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}.$$
Let $s := \sqrt{1 - t^2} \in (0, 1]$ measure the distance to the critical Type-I/Type-II Lifshitz threshold $|t| = 1$. Throughout the paper, we assume the potential $U \in L^\infty(\mathbb{R}^2)$ is nonnegative, compactly supported in $[-L, L]^2$ for some $L > 0$, and satisfies $\int_{\mathbb{R}^2} U(x, y)\,dx\,dy > 0$.

Let $H_0 := H(t, 0)$ denote the unperturbed operator with domain $\mathcal{D}(H_0) = \{ \psi \in \mathcal{H} : (t k_y I + k_x^2 \sigma_x + k_y \sigma_y + D \sigma_z) \hat{\psi} \in \mathcal{H} \}$. In Fourier coordinates $(k_x, k_y) \in \mathbb{R}^2$, the free matrix symbol has eigenvalues
$$\lambda_\pm(k_x, k_y) = t k_y \pm \sqrt{k_x^4 + k_y^2 + D^2}. \tag{2}$$
Minimizing $\lambda_+$ and maximizing $\lambda_-$ over $(k_x, k_y) \in \mathbb{R}^2$ occurs at $k_x = 0$ and $k_y = \mp t D / s$, yielding the essential spectrum $\sigma(H_0) = \sigma_{\mathrm{ess}}(H_0) = (-\infty, -D s] \cup [D s, +\infty)$ and the open spectral gap $(-D s, D s)$. As $s \to 0^+$, the band extrema recede along $k_y = \mp t D / s$ while the gap narrows to width $2 D s$.

This linear-axis tilt differs sharply from two related regimes in the literature. First, Krejčiřík and Antunes [KA20] analyze bound states in semi-Dirac semimetals where the quadratic dispersion enters an off-diagonal mass/gap channel in their Pauli basis, leading to different threshold dispersion. Second, optical conductivity studies of tilted semi-Dirac bands by Chen et al. [CHLC25] tilt along the quadratic axis, whereas tilting along the linear axis preserves an open gap for $|t| < 1$ and induces an anomalous coupling exponent $v = g s^{5/2}$ ($g > 0$). Whereas ordinary two-dimensional weak-coupling thresholds produce a logarithmic divergence (Simon [Sim76]), here the quartic $k_x^4$ term renders the Birman-Schwinger threshold integral algebraically divergent as $z^{-1/4}$ in terms of the normalized upper-edge distance $z := (D s - E)/s^3 \to 0^+$ while leaving a compact one-dimensional square-root operator $R$ whose compression onto the orthogonal complement $h^\perp$ of $h := \sqrt{\int_{\mathbb{R}} U(x, \cdot)\,dx}$ is $Q R Q$.

## Main results {#sec.results}

Define the $x$-integrated potential profile $W_y \in L^\infty(\mathbb{R})$ and its square root $h \in L^2(\mathbb{R})$ by
$$W_y(y) := \int_{\mathbb{R}} U(x, y)\,dx, \qquad h(y) := \sqrt{W_y(y)}. \tag{3}$$
Since $U \ge 0$ is bounded, compactly supported, and has positive integral, $h$ is nonzero in $L^2(\mathbb{R})$ and supported in $[-L, L]$. Let $\hat{h} := h / \|h\|_{L^2(\mathbb{R})}$ and let $Q := I - |\hat{h}\rangle\langle\hat{h}|$ denote the orthogonal projection onto $h^\perp$ in $L^2(\mathbb{R}_y)$. Define the partial isometry $J : L^2(\mathbb{R}_y) \to L^2(\mathbb{R}^2)$ by
$$(J f)(x, y) := \begin{cases} \dfrac{U(x, y)^{1/2}}{h(y)} f(y), & W_y(y) > 0, \\ 0, & W_y(y) = 0, \end{cases} \tag{4}$$
and introduce the spin projections $P_\mp := \frac{1}{2}(I \mp \sigma_y)$ on $\mathbb{C}^2$. For any $E \in (-D s, D s)$, the Birman-Schwinger operator [Bir61; Sch61] on $\mathcal{H}$ is
$$K_E := U^{1/2} (H_0 - E)^{-1} U^{1/2}, \tag{5}$$
which is compact and self-adjoint on $\mathcal{H}$. To isolate the center $-t E / s^2$ of the completed momentum square (replacing the band minimum $-t D / s$ along $E = D s - z s^3$), define the unitary carrier-removal operator $(M_{s, E} \phi)(x, y) := e^{i (t E / s^2) y} \phi(x, y)$ on $\mathcal{H}$, and set $\widetilde{K}_{s, z} := s^{5/2} M_{s, E} K_E M_{s, E}^*$.

```{=latex}
\begin{theorem}[Deep-gap Birman-Schwinger convergence]\label{thm:deepgap}
```
Assume $D > 0$ and $U \in L^\infty(\mathbb{R}^2)$ is compactly supported, nonnegative, with $\int_{\mathbb{R}^2} U > 0$. Fix $z > 0$ and set $E = D s - z s^3$. As $t \to +1^-$ (so $s = \sqrt{1 - t^2} \to 0^+$), the unitarily conjugated operator $\widetilde{K}_{s, z} = s^{5/2} M_{s, E} K_E M_{s, E}^*$ converges in operator norm on $\mathcal{H}$ to $(J T_z^{(4)} J^*) \otimes P_-$, where $T_z^{(4)}$ is the compact self-adjoint integral operator on $L^2(\mathbb{R}_y)$ with kernel
$$T_z^{(4)}(y, y') := h(y) \left[ \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{D}{\sqrt{q^4 + 2 D z}} \exp\!\left(-\sqrt{q^4 + 2 D z}\,|y - y'|\right) \right] h(y'). \tag{6}$$
In the opposite tilt limit $t \to -1^+$, the same norm convergence holds with $P_-$ replaced by $P_+$.
```{=latex}
\end{theorem}
```

<!-- statement
id: thm.deepgap
label: PROVED
-->

As $z \to 0^+$, the integral kernel of $T_z^{(4)}$ diverges solely in the rank-one kernel $h(y) h(y')$ at the algebraic rate $z^{-1/4}$. Subtracting that rank-one channel reveals a bounded, compact, self-adjoint finite-part operator $R$ on $L^2(\mathbb{R}_y)$ with kernel
$$R(y, y') := -D \, h(y) \sqrt{\frac{|y - y'|}{\pi}} \, h(y'). \tag{7}$$
For a compact self-adjoint operator $A$ and threshold $\mu > 0$, write $n_+(A; \mu) := n_{> \mu}(A) := \#\{\lambda \in \sigma_{\mathrm{disc}}(A) : \lambda > \mu\}$ (strict inequality, counting multiplicity), and write $N_{(a, b)}(H)$ for the total multiplicity of discrete eigenvalues of $H$ inside $(a, b)$.

```{=latex}
\begin{theorem}[Open-gap finite-part counting law]\label{thm:counting}
```
Assume $D > 0$ and $U \in L^\infty(\mathbb{R}^2)$ is compactly supported, nonnegative, with $\int_{\mathbb{R}^2} U > 0$. Let $g > 0$ satisfy $1/g \notin \sigma(Q R Q)$. Then there exists $s_1 > 0$ such that for all $s \in (0, s_1]$ and $t = \pm \sqrt{1 - s^2}$, the Hamiltonian $H(t, g s^{5/2})$ has no eigenvalues in $(-D s, 0]$, and its discrete eigenvalue count inside the upper open gap $(0, D s)$ is given by
$$N_{(0, D s)}\big(H(t, g s^{5/2})\big) = 1 + n_{> 1/g}(Q R Q). \tag{8}$$
```{=latex}
\end{theorem}
```

<!-- statement
id: thm.counting
label: PROVED
-->

Because $Q R Q$ depends explicitly on $U$ and $D$, Theorem \ref{thm:counting} yields certified bound-state multiplicities from closed-form bounds on $Q R Q$.

```{=latex}
\begin{theorem}[Unit-square certification]\label{thm:unitsquare}
```
Let $D = 1$ and $U = \mathbf{1}_{[0, 1]^2}$. Then the squared Hilbert-Schmidt norms satisfy $\|R\|_{\mathrm{HS}}^2 = \frac{1}{3\pi} < 1$ and $\|Q R Q\|_{\mathrm{HS}}^2 = \frac{13}{75\pi} - \frac{1}{24} < \frac{2}{144}$, and for the unit-norm trial function $f(y) := \mathbf{1}_{[0, 1/2)}(y) - \mathbf{1}_{[1/2, 1]}(y) \in h^\perp$,
$$\langle f, Q R Q f \rangle = \frac{8\big(1 - 1/\sqrt{2}\big)}{15\sqrt{\pi}} > \frac{1}{12}. \tag{9}$$
Consequently, $1/12 \notin \sigma(Q R Q)$ with $n_{> 1/12}(Q R Q) = 1$, and for all sufficiently small $s > 0$ and $t = \pm \sqrt{1 - s^2}$,
$$N_{(0, s)}\big(H(t, s^{5/2})\big) = 1, \qquad N_{(0, s)}\big(H(t, 12 s^{5/2})\big) = 2. \tag{10}$$
```{=latex}
\end{theorem}
```

<!-- statement
id: thm.unitsquare
label: PROVED
-->

The two bounds in Theorem \ref{thm:unitsquare} show how an explicit non-resonant interval around $1/g$ pins down the exact asymptotic bound-state count in the narrowing gap without computing the full spectrum of $Q R Q$. Throughout, $\lambda_j(A)$ denotes the $j$th largest positive eigenvalue of a compact self-adjoint operator $A$, counting multiplicity. Figure \ref{fig:tilt} illustrates both the closing spectral gap $(-D s, D s)$ of the tilted dispersion relation (2) and the separation between the $z^{-1/4}$ rank-one ground channel of $T_z^{(4)}$ and the remaining finite-part channels $\lambda_1(Q R Q), \lambda_2(Q R Q)$ obtained after removing that divergent mode as $z \to 0^+$.

![Left: free semi-Dirac energy bands along $k_y$ at $k_x = 0$ for $D = 1$, comparing zero tilt ($t = 0$, dotted) against $t = 0.88$ (solid) with the open spectral gap $(-D s, D s)$ shaded. Right: top three eigenvalues of $T_z^{(4)}$ on the unit square as a function of $z = (D s - E)/s^3$, showing the rank-one ground channel diverging proportionally to $z^{-1/4}$ and the remaining excited channels converging to $\lambda_1(Q R Q) > 1/12 > \lambda_2(Q R Q)$ after removing the ground channel.\label{fig:tilt}](figures/fig3_tilt_and_channels.png){width=96%}

<!-- audio-description
Figure 1 shows two side-by-side plots. The left panel plots energy E versus linear momentum ky from -2.2 to 2.2 at kx = 0 for D = 1: dotted gray hyperbolas for t = 0 with gap [-1, 1], and solid blue tilted curves for t = 0.88 bounding a translucent green shaded band (-D s, D s) of width about 0.95. The right panel is a log-log plot of the top three eigenvalues of T_z^{(4)} against decreasing z from 1e-1 down to 1e-4: an orange line rises algebraically as z^{-1/4} from 0.59 to 4.66, while blue and green curves stay nearly flat near 0.103 and 0.041 above and below a dashed black threshold at 1/12.
-->

In the remainder of the paper, Section \ref{sec.resolvent} establishes the gap spectral flow and exact resolvent algebra, Section \ref{sec.convergence} proves Theorems \ref{thm:deepgap} and \ref{thm:counting}, Section \ref{sec.unitsquare} proves Theorem \ref{thm:unitsquare}, and Section \ref{sec.checks} documents the Lean 4, zero-`libm` C99, and numerical verification.

# Resolvent algebra and carrier removal {#sec.resolvent}

## Free dispersion and gap spectral flow {#sec.flow}

We begin by verifying the essential spectrum, compactness of $K_E$, and monotone spectral flow inside the open gap $(-D s, D s)$ via Reed and Simon [RS78].

```{=latex}
\begin{lemma}[Essential spectrum and gap spectral flow]\label{lem:flow}
```
Let $D > 0$, $|t| < 1$, $s = \sqrt{1 - t^2}$, and let $U \in L^\infty(\mathbb{R}^2)$ be compactly supported and nonnegative with $\int_{\mathbb{R}^2} U > 0$. Then:

1. $\sigma_{\mathrm{ess}}(H(t, v)) = \sigma(H_0) = (-\infty, -D s] \cup [D s, +\infty)$ for every $v \in \mathbb{R}$.
2. For every $E \in (-D s, D s)$, $K_E = U^{1/2}(H_0 - E)^{-1} U^{1/2}$ is compact and self-adjoint on $\mathcal{H}$, and $E \mapsto K_E$ is analytic and operator-monotone increasing on $(-D s, D s)$, with $K_E' = U^{1/2}(H_0 - E)^{-2} U^{1/2}$ strictly positive definite on $\ker(K_E - \tau)$ for every $\tau > 0$.
3. For any $-D s < a < b < D s$ and $v > 0$,
   $$N_{(a, b)}(H(t, v)) = n_+(K_b; 1/v) - n_{\ge}(K_a; 1/v), \tag{11}$$
   where $n_{\ge}(A; \tau)$ counts eigenvalues of $A$ at least $\tau$ with multiplicity. Moreover, if $g > 0$ and $s > 0$ satisfy $g \|U\|_\infty s^{3/2} < D$, then $N_{(-D s, 0]}(H(t, g s^{5/2})) = 0$ and $n_{\ge}(K_0; (g s^{5/2})^{-1}) = 0$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.flow
label: PROVED
-->

*Proof of Lemma \ref{lem:flow}.* By unitary equivalence via the 2D Fourier transform, $H_0$ multiplies by $H_0(k_x, k_y) = t k_y I + k_x^2 \sigma_x + k_y \sigma_y + D \sigma_z$, whose eigenvalues are $\lambda_\pm(k_x, k_y)$ in (2). Since $k_x^4 \ge 0$, $\lambda_+(k_x, k_y) \ge t k_y + \sqrt{k_y^2 + D^2}$; differentiating in $k_y$ shows the unique minimum occurs at $k_y = -t D / s$ with value $D s$. Similarly $\max \lambda_- = -D s$, so $\sigma(H_0) = (-\infty, -D s] \cup [D s, +\infty)$.

For $E \in (-D s, D s)$ and $(k_x, k_y) \in \mathbb{R}^2$, $|\lambda_\pm(k_x, k_y) - E| \ge (1 - |t|)\sqrt{k_x^4 + k_y^2 + D^2} - |E| \to +\infty$ as $|(k_x, k_y)| \to \infty$ because $|t| < 1$. Cutting off frequencies to $|(k_x, k_y)| \le R$ approximates $U^{1/2}(H_0 - E)^{-1}$ in operator norm by Hilbert-Schmidt operators (as $U^{1/2}$ is bounded and compactly supported), so $U^{1/2}(H_0 - E)^{-1}$, $v U (H_0 - E)^{-1}$, and $K_E$ are compact. By Weyl's theorem (Reed and Simon [RS78]), $\sigma_{\mathrm{ess}}(H(t, v)) = \sigma_{\mathrm{ess}}(H_0)$.

For $-D s < E_1 < E_2 < D s$, every $\lambda \in \sigma(H_0)$ satisfies $(\lambda - E_2)(\lambda - E_1) > 0$, so the first resolvent identity $K_{E_2} - K_{E_1} = (E_2 - E_1) U^{1/2}(H_0 - E_2)^{-1}(H_0 - E_1)^{-1} U^{1/2} \ge 0$ shows $E \mapsto K_E$ is operator-monotone increasing and analytic with $K_E' = U^{1/2}(H_0 - E)^{-2} U^{1/2}$. If $\phi \in \ker(K_E - \tau)$ for $\tau > 0$ satisfies $\langle \phi, K_E' \phi \rangle = 0$, then $(H_0 - E)^{-1} U^{1/2} \phi = 0$, forcing $U^{1/2}\phi = 0$ and $\tau \phi = K_E \phi = 0$, so $\phi = 0$.

By the Birman-Schwinger correspondence, $\psi \mapsto U^{1/2}\psi$ and $\phi \mapsto v (H_0 - E)^{-1} U^{1/2}\phi$ give linear bijections between $\ker(H(t, v) - E)$ and $\ker(K_E - 1/v)$ for $E \in (-D s, D s)$. Because $K_E$ is analytic and self-adjoint with $K_E' > 0$ on every eigenspace at level $1/v$, every analytic eigenvalue branch $\mu(E)$ from Kato's analytic perturbation theorem [Kat95] crossing $1/v$ in $(a, b)$ has strictly positive slope $\mu'(E) > 0$ at the crossing. Thus no branch crosses $1/v$ downward, crossings at $a$ leave $1/v$ immediately to the right, and crossings at $b$ enter $1/v$ from below; summing multiplicities over $(a, b)$ yields (11).

Finally, at $E = 0$, $\mathrm{dist}(0, \sigma(H_0)) = D s$, so $\|K_0\| \le \|U\|_\infty / (D s)$. When $g \|U\|_\infty s^{3/2} < D$, we have $\|K_0\| < (g s^{5/2})^{-1} = 1/v$. By monotonicity $K_E \le K_0$ for all $E \in (-D s, 0]$, every eigenvalue of $K_E$ lies strictly below $1/v$, so $n_{\ge}(K_0; 1/v) = 0$ and $N_{(-D s, 0]}(H(t, g s^{5/2})) = 0$. $\square$

## Completing the square and spin-projector algebra {#sec.algebra}

Next we record the exact completing-the-square algebra and spin-projector factorization that underlie the $s^{5/2}$ scaling.

```{=latex}
\begin{lemma}[Completed-square resolvent identity]\label{lem:algebra}
```
For all $t \in (-1, 1)$, $s = \sqrt{1 - t^2} > 0$, $D > 0$, $E \in (-D s, D s)$, and $(k_x, k_y) \in \mathbb{R}^2$,
$$(t k_y - E)^2 - (k_x^4 + k_y^2 + D^2) = -\!\left(s^2 \Big(k_y + \frac{t E}{s^2}\Big)^2 + k_x^4 + D^2 - \frac{E^2}{s^2}\right) < 0, \tag{12}$$
and the free resolvent symbol satisfies
$$(H_0(k_x, k_y) - E I)^{-1} = \frac{(E - t k_y) I + k_x^2 \sigma_x + k_y \sigma_y + D \sigma_z}{s^2 \big(k_y + t E / s^2\big)^2 + k_x^4 + D^2 - E^2 / s^2}. \tag{13}$$
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.algebra
label: PROVED
-->

*Proof of Lemma \ref{lem:algebra}.* Expanding the right-hand side of (12) and substituting $s^2 = 1 - t^2$ together with $1 + t^2/s^2 = 1/s^2$ yields $(t k_y - E)^2 - (k_x^4 + k_y^2 + D^2)$; strict negativity holds because $|E| < D s$ implies $D^2 - E^2 / s^2 > 0$ (and (13) extends continuously to $E = 0$ as well). Writing $A(k) := k_x^2 \sigma_x + k_y \sigma_y + D \sigma_z$, the anticommutation relations of the Pauli matrices give $A(k)^2 = (k_x^4 + k_y^2 + D^2) I$. Hence
$$\big((t k_y - E) I + A(k)\big)\big((E - t k_y) I + A(k)\big) = A(k)^2 - (t k_y - E)^2 I,$$
which equals the denominator in (13) times $I$ by (12). $\square$

We now perform the carrier gauge conjugation and anisotropic momentum rescaling.

```{=latex}
\begin{lemma}[Rescaled kernel and spin projection]\label{lem:rescaling}
```
Fix $D > 0$, $|t| < 1$, $s = \sqrt{1 - t^2}$, and $z \in (0, D / s^2)$ so that $E = D s - z s^3 \in (0, D s)$. Set $a := 2 D z - z^2 s^2 > 0$ and
$$B_s(z) := (D - z s^2)(I - t \sigma_y) + s D \sigma_z. \tag{14}$$
Then:

1. Under $k_x = s^{1/2} q$ and $k_y = p - t E / s^2$, writing $\Delta x := x - x'$ and $\Delta y := y - y'$, the operator $\widetilde{K}_{s, z} = s^{5/2} M_{s, E} K_E M_{s, E}^*$ has integral kernel $U^{1/2}(x, y)\, G_{s, z}(\Delta x, \Delta y)\, U^{1/2}(x', y')$, where $G_{s, z}$ is the $L^2$-Fourier distribution
   $$G_{s, z}(\Delta x, \Delta y) := \int_{\mathbb{R}^2} \frac{dq\,dp}{(2\pi)^2} \, e^{i\sqrt{s} q \Delta x + i p \Delta y} \frac{B_s(z) + s p (\sigma_y - t I) + s^2 q^2 \sigma_x}{q^4 + p^2 + a}. \tag{15}$$
2. At $z = 0$, the leading spin matrix $B_s(0) = D(I - t \sigma_y + s \sigma_z)$ satisfies $B_s(0)^2 = 2 D \, B_s(0)$ with exact eigenvalues $2 D$ and $0$. As $t \to +1^-$, $B_s(0) \to 2 D P_-$; as $t \to -1^+$, $B_s(0) \to 2 D P_+$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.rescaling
label: PROVED
-->

*Proof of Lemma \ref{lem:rescaling}.* Substituting $E = D s - z s^3$ gives $D^2 - E^2/s^2 = D^2 - (D - z s^2)^2 = s^2 (2 D z - z^2 s^2) = s^2 a$, so the denominator in (13) at $(k_x, k_y) = (s^{1/2} q, p - t E / s^2)$ equals $s^2(q^4 + p^2 + a)$. In the numerator of (13), $E - t k_y = E(1 + t^2/s^2) - t p = s^{-1}(D - z s^2) - t p$, while $k_y \sigma_y = p \sigma_y - s^{-1} t (D - z s^2)\sigma_y$ and $k_x^2 \sigma_x = s q^2 \sigma_x$. Multiplying by $s$ yields $B_s(z) + s p (\sigma_y - t I) + s^2 q^2 \sigma_x$. Multiplying the kernel by $s^{5/2}$ and changing variables $dk_x \, dk_y = s^{1/2} \, dq \, dp$ produces total scaling $s^{5/2} \cdot s^{1/2} \cdot s^{-1} \cdot s^{-2} = 1$, and conjugation by $M_{s, E}$ cancels $e^{-i (t E / s^2)(y - y')}$, proving (15).

For part 2, since $\sigma_y \sigma_z + \sigma_z \sigma_y = 0$ and $\sigma_y^2 = \sigma_z^2 = I$, we have $(-t \sigma_y + s \sigma_z)^2 = (t^2 + s^2) I = I$. Hence $I - t \sigma_y + s \sigma_z$ has eigenvalues $1 \pm 1 \in \{0, 2\}$ and satisfies $(I - t \sigma_y + s \sigma_z)^2 = 2(I - t \sigma_y + s \sigma_z)$. Multiplying by $D^2$ gives $B_s(0)^2 = 2 D \, B_s(0)$, and taking $s \to 0^+$ at $t = \pm \sqrt{1 - s^2}$ yields $2 D P_\mp$. $\square$

The algebraic denominator and spin-projection identities of Lemmas \ref{lem:algebra} and \ref{lem:rescaling}(2) are independently machine-checked (Section \ref{sec.lean}), while the Fourier rescaling and limits are established above and in Section \ref{sec.convergence}.

# Deep-gap convergence and finite-part reduction {#sec.convergence}

## Proof of Theorem 1 {#sec.proof1}

We establish operator-norm convergence at any fixed $z > 0$ as $s \to 0^+$. Let $e_s \in \mathbb{C}^2$ denote the unit eigenvector of $B_s(0)$ with eigenvalue $2 D$ (chosen continuously so $e_s \to e_- := \frac{1}{\sqrt{2}}(1, -i)^T$ as $t \to +1^-$).

*Proof of Theorem \ref{thm:deepgap}.* Fix $z > 0$ and take $s$ small enough that $z s^2 \le D / 2$, so $a = 2 D z - z^2 s^2 \ge D z > 0$. By (15), write $\widetilde{K}_{s, z} = K_{s, z}^{(0)} + \mathcal{E}_{s, z}$, where $K_{s, z}^{(0)}$ keeps $B_s(z)$ in the numerator and $\mathcal{E}_{s, z}$ contains the terms $s p (\sigma_y - t I)$ and $s^2 q^2 \sigma_x$.

For the error operator $\mathcal{E}_{s, z}$, because the phase in (15) is $e^{i\sqrt{s} q \Delta x}$, returning to physical momentum $k_x = s^{1/2} q$ yields $dq = s^{-1/2} dk_x$, so a multiplier $F(q, p)$ defines the operator $\mathcal{F}^{-1} \big(s^{-1/2} F(k_x / s^{1/2}, p)\big) \mathcal{F}$. By Plancherel's theorem in $(x, y)$ and $\|\sigma_y - t I\| = 1 + |t| < 2$,
$$\|\mathcal{E}_{s, z}\| \le \|U\|_\infty \, s^{-1/2} \sup_{(q, p) \in \mathbb{R}^2} \frac{2 s |p| + s^2 q^2}{q^4 + p^2 + a}.$$
By the arithmetic-geometric mean inequality, $|p| \le \frac{1}{2}(a^{-1/2} p^2 + a^{1/2})$ and $q^2 \le \frac{1}{2}(a^{-1/2} q^4 + a^{1/2})$, so $|p|/(q^4 + p^2 + a) \le (2\sqrt{a})^{-1}$ and $q^2/(q^4 + p^2 + a) \le (2\sqrt{a})^{-1}$, giving
$$\|\mathcal{E}_{s, z}\| \le \|U\|_\infty \frac{2 s^{1/2} + s^{3/2}}{2 \sqrt{D z}} \xrightarrow{s \to 0^+} 0.$$

For $K_{s, z}^{(0)}$, evaluate the $p$-integral for fixed $q$ via the contour identity $\int_{\mathbb{R}} \frac{dp}{2\pi} \frac{e^{i p \Delta y}}{p^2 + m^2} = \frac{1}{2 m} e^{-m |\Delta y|}$ with $m = \sqrt{q^4 + a}$:
$$K_{s, z}^{(0)}\big((x, y), (x', y')\big) = U^{1/2}(x, y) B_s(z) \left[\int_{\mathbb{R}} \frac{dq}{2\pi} \frac{e^{i\sqrt{s} q(x - x')}}{2\sqrt{q^4 + a}} e^{-\sqrt{q^4 + a}\,|y - y'|}\right] U^{1/2}(x', y').$$
Replacing $B_s(z)$ by $2 D P_-$ (for $t \to +1^-$) incurs a kernel norm error bounded by $O(s + z s^2)$ in Hilbert-Schmidt norm because $U$ is supported in $[-L, L]^2$ and $(q^4 + a)^{-1/2} \in L^1(\mathbb{R}_q)$. Likewise, since $|e^{i\sqrt{s} q(x - x')} - 1| \le 2 \min(1, \sqrt{s} L |q|)$ and $(q^4 + a)^{-1/2}$ is integrable on $\mathbb{R}_q$ uniformly for $a \ge D z$, dominated convergence yields
$$\sup_{|x - x'| \le 2 L,\ |y - y'| \le 2 L} \left| \int_{\mathbb{R}} \frac{dq}{2\pi} \left( \frac{e^{i\sqrt{s} q(x - x')} e^{-\sqrt{q^4 + a}\,|y - y'|}}{2\sqrt{q^4 + a}} - \frac{e^{-\sqrt{q^4 + 2 D z}\,|y - y'|}}{2\sqrt{q^4 + 2 D z}} \right) \right| \xrightarrow{s \to 0^+} 0.$$
Since $U^{1/2} \in L^2([-L, L]^2)$, uniform kernel convergence on $[-L, L]^4$ implies Hilbert-Schmidt (hence operator-norm) convergence of $K_{s, z}^{(0)}$ to the operator with kernel $U^{1/2}(x, y) (2 D P_-) \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{e^{-\sqrt{q^4 + 2 D z}\,|y - y'|}}{2\sqrt{q^4 + 2 D z}} U^{1/2}(x', y')$. By definition (4) of $J$, for $W_y(y) > 0$ we have $U^{1/2}(x, y) = \frac{U^{1/2}(x, y)}{h(y)} h(y)$, while $W_y(y) = 0$ implies $U(x, y) = 0$ for a.e. $x$. Hence the limiting operator equals $(J T_z^{(4)} J^*) \otimes P_-$.

Finally, for $t \to -1^+$, $B_s(z) \to 2 D P_+$ instead of $2 D P_-$, and all norm bounds remain identical (equivalently, position-space complex conjugation $\mathcal{C}\psi := \overline{\psi}$ satisfies $\mathcal{C}(-i\partial_y)\mathcal{C}^{-1} = -(-i\partial_y)$, $\mathcal{C}(-i\partial_x)^2\mathcal{C}^{-1} = (-i\partial_x)^2$, and $\mathcal{C}\sigma_y\mathcal{C}^{-1} = -\sigma_y$, hence $\mathcal{C} H(t, v) \mathcal{C}^{-1} = H(-t, v)$ for real $U$ and $\mathcal{C} P_- \mathcal{C}^{-1} = P_+$). This proves Theorem \ref{thm:deepgap}. $\square$

Figure \ref{fig:bsconv} confirms the convergence of Theorem \ref{thm:deepgap} numerically on the unit square $U = \mathbf{1}_{[0, 1]^2}$ at $D = 1$, $z = 10^{-3}$ across $s \in [0.05, 0.20]$, where $\mu_j(K_E)$ denotes the $j$th largest positive eigenvalue of $K_E$ counting multiplicity.

![Convergence of the rescaled 2D Birman-Schwinger eigenvalues $s^{5/2}\mu_j(K_E)$ as $s \to 0^+$ at fixed $z = 10^{-3}$ for $D = 1$, $U = \mathbf{1}_{[0, 1]^2}$. Left: the leading ground channel $s^{5/2}\mu_1$ (which diverges as $z^{-1/4}$ when $z \to 0^+$) approaches the limiting 1D $T_z^{(4)}$ eigenvalue $2.4905$. Right: excited channels $s^{5/2}\mu_2, s^{5/2}\mu_3, s^{5/2}\mu_4$ converge to the corresponding $T_z^{(4)}$ eigenvalues (dotted), with $\lambda_2(T_z^{(4)}) > 1/12$.\label{fig:bsconv}](figures/fig1_bs_convergence.png){width=96%}

<!-- audio-description
Figure 2 has two panels plotting rescaled 2D eigenvalues s^{5/2} mu_j versus s decreasing from 0.200 to 0.050 at z = 1e-3. In the left panel, the blue curve rises monotonically from 2.4816 at s = 0.20 to 2.4880 at s = 0.05 toward the dashed orange line at 2.4905. In the right panel, three curves for mu_2 (blue), mu_3 (green), and mu_4 (pink) descend monotonically toward their dotted 1D T_z^{(4)} limits near 0.1029, 0.0413, and 0.0228; an arrow marks lambda_2(T_z^{(4)}) above the dashed black threshold 1/12.
-->

At fixed $z > 0$, all excited eigenvalues of $s^{5/2} K_E$ remain bounded and converge to those of $T_z^{(4)}$; passing to the gap edge $z \to 0^+$ requires the uniform remainder estimates established next.

## Uniform edge remainder estimates down to z = 0 {#sec.remainder}

To push $z \to 0^+$ and capture the entire upper gap $(0, D s)$, we separate the divergent rank-one constant integral
$$\Phi(a) := \int_{\mathbb{R}^2} \frac{dq\,dp}{(2\pi)^2} \frac{1}{q^4 + p^2 + a}. \tag{16}$$
Evaluating the $q$-integral via upper half-plane residues at $q = (p^2 + a)^{1/4} e^{i \pi / 4}$ and $q = (p^2 + a)^{1/4} e^{3 i \pi / 4}$ gives
$$\int_{\mathbb{R}} \frac{dq}{2\pi} \frac{1}{q^4 + p^2 + a} = \frac{1}{2\sqrt{2}} (p^2 + a)^{-3/4}, \qquad \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{q^2}{q^4 + p^2 + a} = \frac{1}{2\sqrt{2}} (p^2 + a)^{-1/4}. \tag{17}$$
Substituting $p = \sqrt{a} \tan\theta$ in (16) yields the closed form
$$\Phi(a) = \frac{a^{-1/4}}{4\pi\sqrt{2}} \int_{-\pi/2}^{\pi/2} (\cos\theta)^{-1/2}\,d\theta = \frac{B(1/2, 1/4)}{4\pi\sqrt{2}} a^{-1/4} = \frac{\Gamma(1/4)^2}{8\pi^{3/2}} a^{-1/4}. \tag{18}$$
Define the unit vector $\psi_s := \frac{U^{1/2}}{\|h\|_{L^2}} \otimes e_s \in \mathcal{H}$, and decompose
$$\widetilde{K}_{s, z} = \big(2 D \|h\|_{L^2}^2 \Phi(a)\big) |\psi_s\rangle\langle\psi_s| + \mathcal{R}_{s, z}, \tag{19}$$
where $\mathcal{R}_{s, z} := \widetilde{K}_{s, z} - \Phi(a) |U^{1/2}\rangle\langle U^{1/2}| \otimes B_s(0)$. Note that $|U^{1/2}\rangle\langle U^{1/2}| \otimes B_s(0) = 2 D \|h\|_{L^2}^2 |\psi_s\rangle\langle\psi_s|$ by Lemma \ref{lem:rescaling}.

```{=latex}
\begin{lemma}[Uniform edge remainder convergence down to $z = 0$]\label{lem:remainder}
```
Fix $z_0 > 0$ and $s_0 \in (0, 1]$ with $z_0 s_0^2 \le D$ (where $E = 0$ at $z_0 s_0^2 = D$ is also covered by (13) and the same momentum shift). For all $s \in (0, s_0]$ and $z \in (0, z_0]$ with $t = +\sqrt{1 - s^2}$ (respectively $t = -\sqrt{1 - s^2}$), the compact self-adjoint remainder $\mathcal{R}_{s, z}$ in (19) extends continuously in operator norm to $z = 0$, and
$$\lim_{s \to 0^+} \sup_{z \in [0, z_0]} \big\|\mathcal{R}_{s, z} - (J R_z J^*) \otimes P_\mp\big\| = 0, \tag{20}$$
with $P_-$ for $t = +\sqrt{1 - s^2}$ and $P_+$ for $t = -\sqrt{1 - s^2}$, where $R_z$ on $L^2(\mathbb{R}_y)$ has kernel $R_z(y, y') := D h(y) \left[\int_{\mathbb{R}} \frac{dq}{2\pi} \frac{e^{-\sqrt{q^4 + 2 D z}\,|y - y'|} - 1}{\sqrt{q^4 + 2 D z}}\right] h(y')$. Moreover, $\|R_z - R\|_{\mathrm{HS}} \to 0$ as $z \to 0^+$, where $R$ is the compact self-adjoint operator (7).
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.remainder
label: PROVED
-->

*Proof of Lemma \ref{lem:remainder}.* Without loss of generality take $t \to +1^-$ (with $P_-$). We split $\mathcal{R}_{s, z}$ into four pieces using the frequency cutoff $|p| \le 1$ vs. $|p| > 1$ and the replacement of $B_s(z)$ by $B_s(0)$ in the subtracted rank-one term.

1. *Spin-mass shift in the subtracted term.* Since $B_s(z) - B_s(0) = -z s^2 (I - t \sigma_y)$, the difference $\Phi(a) |U^{1/2}\rangle\langle U^{1/2}| \otimes (B_s(z) - B_s(0))$ has operator norm at most $2 z s^2 \|h\|^2 \Phi(a) \le C s^2 z^{3/4}$ (as $a \ge D z$), which is continuous down to $z = 0$ and vanishes as $O(s^2)$ uniformly on $z \in [0, z_0]$.

2. *Low-frequency band $|p| \le 1$.* Let $\mathcal{R}_{s, z}^{\le 1}$ denote the contribution of $|p| \le 1$ to $\widetilde{K}_{s, z} - \Phi(a) |U^{1/2}\rangle\langle U^{1/2}| \otimes B_s(z)$. Its kernel between $U^{1/2}(x, y)$ and $U^{1/2}(x', y')$ is $\int_{|p| \le 1} \frac{dp}{2\pi} \mathcal{M}_{s, z}(p; \Delta x, \Delta y)$, where $\Delta x = x - x'$, $\Delta y = y - y'$, and
   $$\mathcal{M}_{s, z}(p; \Delta x, \Delta y) := \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{B_s(z) \big(e^{i\sqrt{s} q \Delta x + i p \Delta y} - 1\big) + \big(s p (\sigma_y - t I) + s^2 q^2 \sigma_x\big) e^{i\sqrt{s} q \Delta x + i p \Delta y}}{q^4 + p^2 + a}.$$
   Write $e^{i\sqrt{s} q \Delta x + i p \Delta y} - 1 = e^{i p \Delta y}(e^{i\sqrt{s} q \Delta x} - 1) + (e^{i p \Delta y} - 1)$. Because $(q^4 + p^2 + a)^{-1}$ is even in $q$, the odd imaginary part $i \sin(\sqrt{s} q \Delta x)$ integrates to zero for every $p \neq 0$ and $a \ge 0$, leaving $\cos(\sqrt{s} q \Delta x) - 1$. Using $0 \le 1 - \cos(\sqrt{s} q \Delta x) \le \frac{1}{2} s q^2 (\Delta x)^2 \le 2 s L^2 q^2$ on $\mathrm{supp}(U) \subset [-L, L]^2$, together with $|e^{i p \Delta y} - 1| \le 2 L |p|$ and the exact identities (17), we obtain for all $p \in [-1, 1] \setminus \{0\}$ and all $a \ge 0$:
   $$\big\|\mathcal{M}_{s, z}(p; \Delta x, \Delta y)\big\| \le \|B_s(z)\| \left(\frac{s L^2}{\sqrt{2}} |p|^{-1/2} + \frac{L}{\sqrt{2}} |p|^{-1/2}\right) + \frac{s}{\sqrt{2}} |p|^{-1/2} + \frac{s^2}{2\sqrt{2}} |p|^{-1/2}.$$
   Since $|p|^{-1/2} \in L^1([-1, 1])$, the kernel of $\mathcal{R}_{s, z}^{\le 1}$ is uniformly bounded on $[-L, L]^4$ for all $s \in (0, s_0]$ and $z \in [0, z_0]$. Dominated convergence in $(p, q)$ implies continuity in operator (and Hilbert-Schmidt) norm down to $z = 0$ at fixed $s$, as well as uniform convergence on $[0, z_0]$ as $s \to 0^+$ to the $|p| \le 1$ piece of $(J R_z J^*) \otimes P_-$.

3. *High-frequency band $|p| > 1$.* On $|p| > 1$, write $\mathcal{R}_{s, z}^{>1} := \widetilde{K}_{s, z}^{>1} - \Phi_{>1}(a) |U^{1/2}\rangle\langle U^{1/2}| \otimes B_s(z)$, treating the subtracted constant separately from the unsubtracted high-frequency operator $\widetilde{K}_{s, z}^{>1}$. By (17), $\Phi_{>1}(a) = \frac{1}{2\sqrt{2}} \int_{|p| > 1} \frac{dp}{2\pi} (p^2 + a)^{-3/4} \le (\sqrt{2}\pi)^{-1}$, which is uniformly continuous for $a \ge 0$ by the integrable $|p|^{-3/2}$ majorant, and $|a - 2 D z| = z^2 s^2 \le s^2 z_0^2$. For the unsubtracted operator $\widetilde{K}_{s, z}^{>1}$, Plancherel's theorem in $(x, y)$ (with the $s^{-1/2}$ Jacobian from $k_x = s^{1/2} q$) bounds the error terms $s p (\sigma_y - t I)$ and $s^2 q^2 \sigma_x$ uniformly in $a \ge 0$ by
   $$\|U\|_\infty \, s^{-1/2} \sup_{q \in \mathbb{R},\ |p| > 1} \frac{2 s |p| + s^2 q^2}{q^4 + p^2 + a} \le \|U\|_\infty \left(2 s^{1/2} + \frac{s^{3/2}}{2}\right).$$
   For the $B_s(z) (e^{i\sqrt{s} q \Delta x} - 1)$ difference on $|p| > 1$, symmetrizing in $q$ gives for each fixed $|p| > 1$ an $x$-kernel on $[-L, L]^2$ bounded pointwise by
   $$\left| \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{e^{i\sqrt{s} q (x - x')} - 1}{q^4 + p^2 + a} \right| = \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{1 - \cos(\sqrt{s} q (x - x'))}{q^4 + p^2 + a} \le \frac{s L^2}{\sqrt{2}} |p|^{-1/2}.$$
   Applying Schur's test on $L^2([-L, L]_x)$ followed by Plancherel's theorem in $y$ bounds this $x$-phase error by $2 L \cdot \frac{s L^2}{\sqrt{2}} \|U\|_\infty \|B_s(z)\| = O(s)$ uniformly in $z \in [0, z_0]$. On $|p| > 1$, the denominator satisfies $q^4 + p^2 + a \ge 1$, so $\widetilde{K}_{s, z}^{>1}$ is Lipschitz continuous in $z \in [0, z_0]$ in operator norm and converges uniformly on $[0, z_0]$ as $s \to 0^+$ to the $|p| > 1$ Fourier part $(J T_{z, >1}^{(4)} J^*) \otimes P_-$. Subtracting the uniform limit $2 D \Phi_{>1}(2 D z) |U^{1/2}\rangle\langle U^{1/2}| \otimes P_-$ of $\Phi_{>1}(a) |U^{1/2}\rangle\langle U^{1/2}| \otimes B_s(z)$ shows that $\mathcal{R}_{s, z}^{>1}$ converges uniformly on $[0, z_0]$ to the $|p| > 1$ Fourier part of $(J R_z J^*) \otimes P_-$.

4. *Convergence of $R_z$ to $R$.* Recombining the $|p| \le 1$ and $|p| > 1$ Fourier parts of $R_z$ via $\int_{\mathbb{R}} \frac{dp}{2\pi} \frac{e^{i p \Delta y} - 1}{p^2 + q^4 + 2Dz} = \frac{e^{-\sqrt{q^4 + 2Dz}|\Delta y|} - 1}{2\sqrt{q^4 + 2Dz}}$ gives the stated kernel of $R_z$. Because $1 - e^{-u} \le \min(1, u)$ for $u \ge 0$, the integrand is dominated uniformly in $z \ge 0$ and $|y - y'| \le 2 L$ by $2 L$ on $|q| \le 1$ and by $q^{-2}$ on $|q| > 1$, both in $L^1(\mathbb{R}_q)$. Letting $z \to 0^+$ pointwise and evaluating $I(d) := \int_{\mathbb{R}} \frac{dq}{2\pi} \frac{e^{-q^2 d} - 1}{q^2}$ for $d > 0$ via differentiation $I'(d) = -\int_{\mathbb{R}} \frac{dq}{2\pi} e^{-q^2 d} = -\frac{1}{2\sqrt{\pi}} d^{-1/2}$ with $I(0) = 0$ gives $I(d) = -\sqrt{d/\pi}$. Thus $\|R_z - R\|_{\mathrm{HS}} \to 0$ as $z \to 0^+$. $\square$

Together, these four estimates establish uniform operator-norm control of the remainder all the way to the gap threshold $z = 0$, allowing us to isolate the divergent rank-one mode in the next subsection.

## Block Schur complement inertia and proof of Theorem 2 {#sec.proof2}

To pass from the divergent ground mode in (19) to the finite-part eigenvalue count on $h^\perp$, we use a Hilbert-space block Schur complement inertia lemma.

```{=latex}
\begin{lemma}[Block Schur complement inertia]\label{lem:schur}
```
Let $\mathcal{H} = \mathbb{C}\psi \oplus \psi^\perp$ for a unit vector $\psi \in \mathcal{H}$, and let $Q_\psi := I - |\psi\rangle\langle\psi|$. Suppose a compact self-adjoint operator $T$ on $\mathcal{H}$ takes the block form
$$T = \begin{pmatrix} d_0 & w^* \\ w & Q_\psi A Q_\psi \end{pmatrix},$$
where $d_0 \in \mathbb{R}$, $w \in \psi^\perp$, and $A$ is bounded self-adjoint. If $\mu > 0$ satisfies $d_0 > \mu$, then extending $S := Q_\psi A Q_\psi - \frac{1}{d_0 - \mu} |w\rangle\langle w|$ on $\psi^\perp$ by zero on $\mathbb{C}\psi$ gives
$$n_+(T; \mu) = 1 + n_+(S; \mu). \tag{21}$$
```{=latex}
\end{lemma}
```

<!-- statement
id: lem.schur
label: PROVED
-->

*Proof of Lemma \ref{lem:schur}.* Set $\delta_0 := d_0 - \mu > 0$. On $\mathbb{C}\psi \oplus \psi^\perp$, the shifted operator $T - \mu I$ factors via the bounded invertible congruence $L := \begin{pmatrix} 1 & 0 \\ w/\delta_0 & Q_\psi \end{pmatrix}$ as
$$T - \mu I = L \begin{pmatrix} \delta_0 & 0 \\ 0 & S - \mu Q_\psi \end{pmatrix} L^*.$$
By the min-max characterization, $n_+(T; \mu)$ equals the supremum of dimensions of finite-dimensional subspaces $W \subset \mathcal{H}$ on which $\langle u, (T - \mu I) u \rangle > 0$ for all $u \in W \setminus \{0\}$. Since $L^*$ is a linear isomorphism, $W$ has this positivity property if and only if $L^* W$ does for $\mathrm{diag}(\delta_0, S - \mu Q_\psi)$. Because $\delta_0 > 0$ on $\mathbb{C}\psi$ and $\mu > 0$, the maximal positive dimension is $1 + n_+(S; \mu)$. $\square$

The real quadratic-form congruence and both finite-dimensional subspace inertia bounds underlying Lemma \ref{lem:schur} are independently machine-checked (Section \ref{sec.lean}), while the complex extension and infinite-dimensional spectral projection identification are proved above.

*Proof of Theorem \ref{thm:counting}.* Fix $g > 0$ with $\mu := 1/g \notin \sigma(Q R Q)$. Since $Q R Q$ is compact and self-adjoint and $\mu > 0$, $\delta := \mathrm{dist}(\mu, \sigma(Q R Q)) > 0$. Set $Q_s := I - |\psi_s\rangle\langle\psi_s|$ and write $\widetilde{K}_{s, z}$ from (19) in the block form of Lemma \ref{lem:schur} on $\mathbb{C}\psi_s \oplus \psi_s^\perp$, with
$$d_0(s, z) = 2 D \|h\|_{L^2}^2 \Phi(a) + \langle \psi_s, \mathcal{R}_{s, z} \psi_s \rangle, \qquad w_{s, z} = Q_s \mathcal{R}_{s, z} \psi_s, \qquad A_{s, z} = \mathcal{R}_{s, z}.$$
By Lemma \ref{lem:remainder}, $\|\mathcal{R}_{s, z}\|$ is bounded uniformly for $s \in (0, s_0]$ and $z \in [0, z_0]$, and as $s \to 0^+$, $\mathcal{R}_{s, 0} \to (J R J^*) \otimes P_-$ in operator norm (for $t \to +1^-$; similarly $P_+$ for $t \to -1^+$), while $\psi_s \to (J \hat{h}) \otimes e_-$. Thus $Q_s \to Q_0 := I - |J\hat{h} \otimes e_-\rangle\langle J\hat{h} \otimes e_-|$ in operator norm. Since $P_- e_- = e_-$ and $J^*(J\hat{h}) = \hat{h}$, we have $Q_0 ((J R J^*) \otimes P_-) Q_0 = (J Q R Q J^*) \otimes P_-$. Because $J^* J = I_{\{W_y > 0\}}$ and $R$ vanishes on $\{W_y = 0\}$, the nonzero spectrum of $(J Q R Q J^*) \otimes P_-$ (with multiplicities) coincides with that of $Q R Q$.

Choose $s_1 \in (0, s_0]$ so small that for all $s \in (0, s_1]$: (i) $g \|U\|_\infty s^{3/2} < D$, and (ii) $\| Q_s \mathcal{R}_{s, 0} Q_s - (J Q R Q J^*) \otimes P_- \| < \delta / 2$. By Lemma \ref{lem:flow}(3), (i) ensures $N_{(-D s, 0]}(H(t, g s^{5/2})) = 0$ and $n_{\ge}(K_0; \mu / s^{5/2}) = 0$.

Now fix any $s \in (0, s_1]$. As $z \to 0^+$, $a = 2 D z - z^2 s^2 \to 0^+$, so $\Phi(a) \to +\infty$ while $\langle \psi_s, \mathcal{R}_{s, z} \psi_s \rangle$ and $\|w_{s, z}\|$ remain bounded. Thus for all sufficiently small $z > 0$, we have $d_0(s, z) > \mu$, and the Schur complement $S_{s, z} := Q_s \mathcal{R}_{s, z} Q_s - \frac{1}{d_0(s, z) - \mu} |w_{s, z}\rangle\langle w_{s, z}|$ satisfies $\|S_{s, z} - Q_s \mathcal{R}_{s, 0} Q_s\| < \delta / 2$, whence $\|S_{s, z} - (J Q R Q J^*) \otimes P_-\| < \delta$. By Weyl's eigenvalue stability inequality for compact self-adjoint operators, no eigenvalue of $S_{s, z}$ can cross $\mu$, so $n_+(S_{s, z}; \mu) = n_{> 1/g}(Q R Q)$. Applying Lemma \ref{lem:schur} and Lemma \ref{lem:flow}(3) on the interval $(0, D s - z s^3)$ gives
$$N_{(0, D s - z s^3)}\big(H(t, g s^{5/2})\big) = n_+(\widetilde{K}_{s, z}; \mu) = 1 + n_+(S_{s, z}; \mu) = 1 + n_{> 1/g}(Q R Q)$$
for all sufficiently small $z > 0$. Letting $z \to 0^+$ yields $(0, D s) = \bigcup_{z > 0} (0, D s - z s^3)$ and establishes (8). $\square$

# Unit-square certification {#sec.unitsquare}

## Hilbert-Schmidt bound, Rayleigh witness, and proof of Theorem 3 {#sec.proof3}

We now specialize to $D = 1$ and $U = \mathbf{1}_{[0, 1]^2}$, where $W_y = h = \mathbf{1}_{[0, 1]}$ and $R(y, y') = -\sqrt{|y - y'|/\pi}$ on $L^2([0, 1])$.

*Proof of Theorem \ref{thm:unitsquare}.* The squared Hilbert-Schmidt norm of $R$ on $L^2([0, 1])$ is
$$\|R\|_{\mathrm{HS}}^2 = \int_0^1 \int_0^1 \frac{|y - y'|}{\pi}\,dy\,dy' = \frac{2}{\pi} \int_0^1 \int_0^y (y - y')\,dy'\,dy = \frac{2}{\pi} \int_0^1 \frac{y^2}{2}\,dy = \frac{1}{3\pi}.$$
Since $\pi > 3$, we have $\|Q R Q\| \le \|R\| \le \|R\|_{\mathrm{HS}} = \frac{1}{\sqrt{3\pi}} < \frac{1}{3} < 1$. Therefore $1 \notin \sigma(Q R Q)$ and $n_{> 1}(Q R Q) = 0$. By Theorem \ref{thm:counting}, $N_{(0, s)}(H(t, s^{5/2})) = 1$ for all sufficiently small $s > 0$.

For $g = 12$, consider the unit-norm trial vector $f = \mathbf{1}_{[0, 1/2)} - \mathbf{1}_{[1/2, 1]}$. Clearly $\int_0^1 f(y)\,dy = 0$, so $f \in h^\perp$ and $Q f = f$. Setting $F(L) := \int_0^L \int_0^L \sqrt{|y - y'|}\,dy\,dy' = 2 \int_0^L (L - u) u^{1/2}\,du = \frac{8}{15} L^{5/2}$, decomposing $[0, 1]^2$ into quadrants of side $1/2$ gives
$$\langle f, Q R Q f \rangle = -\frac{1}{\sqrt{\pi}} \big(2 F(1/2) - (F(1) - 2 F(1/2))\big) = \frac{F(1) - 4 F(1/2)}{\sqrt{\pi}} = \frac{8\big(1 - 1/\sqrt{2}\big)}{15\sqrt{\pi}}.$$
Using the rational outward brackets $\sqrt{2} > 7/5$ (since $50 > 49$) and $\pi < 22/7$, we have $1 - 1/\sqrt{2} > 2/7$ and hence
$$\langle f, Q R Q f \rangle > \frac{16/7}{15\sqrt{22/7}} > \frac{1}{12} \iff \left(\frac{192}{7}\right)^2 = \frac{36864}{49} > \frac{34650}{49} = 225 \cdot \frac{22}{7}.$$
By the Rayleigh-Ritz principle, $\lambda_1(Q R Q) \ge \langle f, Q R Q f \rangle > 1/12$. To bound any remaining positive spectrum above $\frac{1}{12}$, evaluate $R u$ for $u := \mathbf{1}_{[0, 1]}$:
$$(R u)(y) = -\frac{1}{\sqrt{\pi}}\left(\int_0^y \sqrt{y - y'}\,dy' + \int_y^1 \sqrt{y' - y}\,dy'\right) = -\frac{2}{3\sqrt{\pi}}\big(y^{3/2} + (1 - y)^{3/2}\big).$$
Using $\int_0^1 y^{3/2}(1 - y)^{3/2}\,dy = B(5/2, 5/2) = \frac{3\pi}{128}$, we find $\|R u\|_{L^2}^2 = \frac{1}{48} + \frac{2}{9\pi}$ and $\langle u, R u\rangle = -\frac{8}{15\sqrt{\pi}}$. Expanding the orthogonal projection $Q = I - |u\rangle\langle u|$ yields
$$\|Q R Q\|_{\mathrm{HS}}^2 = \|R\|_{\mathrm{HS}}^2 - 2\|R u\|_{L^2}^2 + |\langle u, R u\rangle|^2 = \frac{13}{75\pi} - \frac{1}{24}.$$
Since $\pi > \frac{78}{25} = 3.12$, we have $\frac{13}{75\pi} < \frac{1}{18} = \frac{1}{24} + \frac{2}{144}$, and therefore $\|Q R Q\|_{\mathrm{HS}}^2 < \frac{2}{144}$. Every remaining eigenvalue $\lambda$ of $Q R Q$ other than the leading $\lambda_1(Q R Q)$ satisfies $\lambda_1(Q R Q)^2 + \lambda^2 \le \|Q R Q\|_{\mathrm{HS}}^2 < \frac{2}{144}$ (and hence $|\lambda| < \frac{1}{12}$ regardless of whether any further positive eigenvalue exists). Thus $1/12 \notin \sigma(Q R Q)$ and $n_{> 1/12}(Q R Q) = 1$, so Theorem \ref{thm:counting} yields the exact count $N_{(0, s)}(H(t, 12 s^{5/2})) = 2$ for all sufficiently small $s > 0$. $\square$

Table \ref{tab:unitsquare} compares the direct 2D Birman-Schwinger eigenvalues $s^{5/2} \mu_k(K_E)$ (discretized on a $7 \times 80$ grid at $s = 0.05$, $z = 10^{-3}$) with the 1D quartic-Yukawa operator $T_z^{(4)}$ ($N_y = 300$) and the finite-part operator $Q R Q$ ($N_y = 600$).

| Channel index | Two-dimensional $s^{5/2} K_E$ ($s = 0.05$) | 1D $T_z^{(4)}$ ($z = 10^{-3}$) | Limit $Q R Q$ ($z = 0^+$) |
|:---:|---:|---:|---:|
| $k = 1$ | $2.488045$ | $2.490518$ |  |
| $k = 2$ | $0.103472$ | $0.102851$ | $0.103157$ |
| $k = 3$ | $0.042117$ | $0.041342$ | $0.041746$ |
| $k = 4$ | $0.024650$ | $0.022840$ | $0.022886$ |
| $k = 5$ | $0.016954$ | $0.015177$ | $0.015251$ |

: Eigenvalues of $s^{5/2} K_E$ ($s = 0.05, z = 10^{-3}$, $7 \times 80$ grid) versus 1D $T_z^{(4)}$ ($N_y = 300$) and $Q R Q$ ($N_y = 600$) on $U = \mathbf{1}_{[0, 1]^2}$, $D = 1$. In the limiting 1D operator $T_z^{(4)}$, the $k = 1$ ground channel obeys the two-term $z \to 0^+$ estimate $2 \Phi(2 z) - \frac{8}{15\sqrt{\pi}} \approx 2.489842$ at $z = 10^{-3}$ (and diverges as $z \to 0^+$); compressing onto $h^\perp$ orthogonalizes out the limiting ground mode along $h$, so channels $k \ge 2$ match $\lambda_{k - 1}(Q R Q)$ and the $k = 1$ entry for $Q R Q$ is left blank.\label{tab:unitsquare}

Figure \ref{fig:qrq} displays the finite-part spectrum $\lambda_k(Q R Q)$ alongside the Rayleigh witness $0.088132 > 1/12$ and the resulting step staircase for $1 + n_{> 1/g}(Q R Q)$.

![Left: leading eigenvalues $\lambda_k(Q R Q)$ on $[0, 1]$ for $D = 1$, bounded above by $\|R\|_{\mathrm{HS}} = 1/\sqrt{3\pi} \approx 0.326$ and with $\lambda_1 \approx 0.1032$ certified above $1/12$ by the Rayleigh witness $0.088132$. Right: numerical step staircase $1 + n_{> 1/g}(Q R Q)$ away from resonances as a function of $g$, marking the certified exact counts at $g = 1$ and $g = 12$.\label{fig:qrq}](figures/fig2_qrq_counting.png){width=96%}

<!-- audio-description
Figure 3 shows two panels for the unit square U = 1_{[0,1]^2} at D = 1. The left panel is a bar chart of the first six eigenvalues of Q R Q, descending from 0.1032 at k = 1 to 0.0084 at k = 6, with horizontal lines at ||R||_HS = 0.326 (dotted pink), the Rayleigh witness 0.0881 (dash-dot green), and 1/12 = 0.0833 (dashed orange). The right panel shows the numerical integer staircase 1 + n_{>1/g}(Q R Q) stepping from 1 to 4 as g increases from 0.5 to 45, with green circle and orange square markers at the certified exact counts (1, 1) and (12, 2).
-->

The rational inequality bounds of Theorem \ref{thm:unitsquare} are verified independently in both Lean 4 and our zero-`libm` C99 rational certifier (Section \ref{sec.checks}).

# Formal verification and numerical checks {#sec.checks}

## Scope {#sec.scope}

The theorems in this paper apply to the two-dimensional tilted massive semi-Dirac Hamiltonian (1) with positive mass $D > 0$, subcritical tilt $|t| < 1$ approaching $|t| = 1$ along the linear direction $y$, and bounded compactly supported nonnegative potentials $U$ of positive integral. Threshold resonance couplings satisfying $1/g \in \sigma(Q R Q)$ lie outside the scope of the generic exact-count equality in Theorem \ref{thm:counting}, whereas Theorem \ref{thm:unitsquare} establishes nonresonance and exact count $2$ at $g = 12$ on the unit square. Potentials without compact support or of indefinite sign, as well as massless ($D = 0$) or critically tilted or overtilted ($|t| \ge 1$) regimes lacking an open spectral gap, lie outside the scope of this work.

## Lean 4 formalization {#sec.lean}

The Lean 4 formal library (built on Mathlib `v4.36.0`) formalizes 11 theorems covering the algebraic, matrix-projection, real Schur-inertia, and unit-square arithmetic core, verified by both the default Lean kernel and the fresh kernel replay checker (`leanchecker`) with zero placeholders in the proof modules and only the standard axioms `propext`, `Classical.choice`, and `Quot.sound`:

- Completing-the-square denominator identity (12) and strict positivity throughout the open spectral gap $|E| < D |s|$ (2 theorems).
- Scaled projection identity $B_s(0)^2 = 2 D \, B_s(0)$ and the endpoint spin projections $P_\mp$ at $t = \pm 1, s = 0$ (3 theorems).
- Block Schur complement quadratic-form congruence factorization and both finite-dimensional subspace inertia inequalities on real inner product spaces with $d_0 - \mu > 0$ (3 theorems).
- Real unit-square inequalities $\|R\|_{\mathrm{HS}}^2 = 1/(3\pi) < 1$, (9), and $\|Q R Q\|_{\mathrm{HS}}^2 = \frac{13}{75\pi} - \frac{1}{24} < \frac{2}{144}$ from Mathlib's $\pi$ bounds (3 theorems).

The functional-analytic operator-norm convergence steps (Theorems \ref{thm:deepgap} and \ref{thm:counting}, Lemmas \ref{lem:flow} and \ref{lem:remainder}, the Fourier rescaling and limits in Lemma \ref{lem:rescaling}, the complex infinite-dimensional projection step in Lemma \ref{lem:schur}, and the integral evaluations in Theorem \ref{thm:unitsquare}) are proved analytically in Sections \ref{sec.resolvent} through \ref{sec.unitsquare}.

## Zero-libm C99 and Python checks {#sec.numerics}

An independent zero-`libm` C99 certifier verifies exact integer cross-products for the completed-square identity, rational Pythagorean triples for $B_s(0)^2 = 2 D \, B_s(0)$, outward $\pi$ and $\sqrt{2}$ brackets for all three inequalities in Theorem \ref{thm:unitsquare}, and paired sabotage controls. Pure-Python scripts verify five symbolic check groups covering six matrix and integral identities, 30-digit numerical quadratures, 2D-to-1D Birman-Schwinger convergence on the unit square, a piecewise smooth compactly supported asymmetric potential $U(x, y) = (1 - x^2)(1 - y^2)(1 + \frac{1}{2} y)\mathbf{1}_{[-1, 1]^2}(x, y)$ at $D = 1.5, s = 0.05, z = 0.002$, negative-tilt spectral invariance at $s = 0.05$, and two-endpoint open-gap flow counts. Table \ref{tab:checks} summarizes all computational checks.

| Component | Scope checked | Outcome |
|:---|:---|:---|
| Lean 4 formal library | 11 core algebraic, Schur, and arithmetic theorems | Verified by default kernel and `leanchecker`, standard axioms only |
| Zero-libm C99 certifier | Rational algebra, Thm. \ref{thm:unitsquare} brackets, sabotage controls | 1 control passed, 5 mutants rejected |
| Symbolic algebra check | 5 check groups across 6 identities | All five symbolic check groups passed |
| 30-digit quadrature | $\Phi(1)$ quad, $I(d) = -\sqrt{d/\pi}$, Thm. \ref{thm:unitsquare} | Measured $\Phi(1)$ quad diff $4.93 \times 10^{-32}$ |
| 2D vs. 1D Birman-Schwinger | Pos. tilt unit sq. ($s \in \{0.20, 0.10, 0.05\}$); neg. tilt ($s=0.05$); asym. $U$ ($s=0.05$) | Unit-sq. 5-ch max diff $0.00247$ ($s=0.05$), $0.01620$ ($s=0.20$); counts $(1, 2)$; neg. diff $< 10^{-12}$; asym. 4-ch diff $0.01624$ |

: Summary of formal, zero-`libm` C99, symbolic, and numerical verification receipts.\label{tab:checks}

The numerical checks test finite-dimensional discretizations on specific potentials and do not substitute for the analytic proofs in Sections \ref{sec.resolvent} through \ref{sec.unitsquare}.

# Concluding remarks {#sec.concluding}

We have established that tilting a two-dimensional massive semi-Dirac operator along its linear momentum axis toward the critical Lifshitz threshold $|t| = 1$ selects the anomalous coupling scale $v = g s^{5/2}$ and produces an algebraic $z^{-1/4}$ singularity rather than a logarithmic weak-coupling divergence (Simon [Sim76]). Rescaling $(k_x, k_y) = (s^{1/2} q, p - t E / s^2)$ after removing the carrier momentum reduces the conjugated operator $s^{5/2} M_{s, E} K_E M_{s, E}^*$ along $E = D s - z s^3$ ($z > 0$) in operator norm to $(J T_z^{(4)} J^*) \otimes P_\mp$. Subtracting its $z^{-1/4}$ divergent ground channel along $h = \sqrt{W_y}$ leaves a norm-continuous remainder converging uniformly down to $z = 0$ toward the embedded family $R_z \to R$, whose compression $Q R Q$ onto $h^\perp$ is compact and self-adjoint. Consequently, for every non-resonant coupling $1/g \notin \sigma(Q R Q)$, the open upper gap $(0, D s)$ hosts exactly $1 + n_{> 1/g}(Q R Q)$ discrete eigenvalues for small $s > 0$, while $(-D s, 0]$ remains empty, and on the unit square with $D = 1$ this law yields certified exact counts $1$ at $g = 1$ and $2$ at $g = 12$.

# Code and data {#sec.code}

The companion repository archives the Lean 4 project, Python verification and figure scripts, zero-`libm` C99 certifier, figures, companion introduction, and verification logs and SHA-256 checksums. Running `make -B check`, `make -B c99` (which invokes the `gcc` on `PATH` and must be run separately per compiler to repeat both archived strict `-ffp-contract=off -mno-fma -fno-builtin`, `-O0 == -O2 == UBSan+ASan`, `FMA=0`, and five-mutant receipts), `make -B figures`, `make -B pdf`, and `make -B lean` reproduces the respective local verification, figure, PDF, and formal build outputs. The code and data are archived at https://github.com/mik-tf/tilted-semi-dirac-2d-lifshitz-finite-part-count (DOI: 10.5281/zenodo.25837404).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to M. Klaus and B. Simon, whose coupling-threshold Birman-Schwinger expansion in *Coupling constant thresholds in nonrelativistic quantum mechanics. I*, Ann. Physics [KS80], is the starting point of the finite-part Schur reduction developed here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google) and ChatGPT (OpenAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

**[Ban09]** S. Banerjee, R. R. P. Singh, V. Pardo, W. E. Pickett, *Tight-binding modeling and low-energy behavior of the semi-Dirac point*, Phys. Rev. Lett. **103** (2009), 016402, doi:10.1103/PhysRevLett.103.016402.

**[Bir61]** M. Š. Birman, *On the spectrum of singular boundary-value problems*, Mat. Sb. (N.S.) **55(97)** (1961), no. 2, 125-174.

**[CHLC25]** X. Chen, J.-T. Hou, L. Liang, J. Lu, H. Guo, C.-X. Yan, H.-R. Chang, *Interband optical conductivity in two-dimensional semi-Dirac bands tilting along the quadratic dispersion*, arXiv:2510.06591 (2025).

**[KA20]** D. Krejčiřík, P. R. S. Antunes, *Bound states in semi-Dirac semi-metals*, arXiv:2007.01643 (2020).

**[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, Springer-Verlag, Berlin, 1995.

**[KS80]** M. Klaus, B. Simon, *Coupling constant thresholds in nonrelativistic quantum mechanics. I. Short-range two-body case*, Ann. Physics **130** (1980), no. 2, 251-281, doi:10.1016/0003-4916(80)90338-3.

**[RS78]** M. Reed, B. Simon, *Methods of Modern Mathematical Physics. IV. Analysis of Operators*, Academic Press, New York, 1978.

**[Sch61]** J. Schwinger, *On the bound states of a given potential*, Proc. Natl. Acad. Sci. USA **47** (1961), no. 1, 122-129, doi:10.1073/pnas.47.1.122.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Physics **97** (1976), no. 2, 279-288, doi:10.1016/0003-4916(76)90038-5.

**[Vol17]** G. E. Volovik, *Topological Lifshitz transitions*, Low Temp. Phys. **43** (2017), no. 1, 47-55, doi:10.1063/1.4974185.
