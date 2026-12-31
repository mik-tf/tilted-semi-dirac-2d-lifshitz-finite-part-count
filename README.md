# Anomalous Lifshitz Scaling and Nonresonant One-Dimensional Finite-Part Edge Counting for Two-Dimensional Linear-Tilt Massive Semi-Dirac Fermions

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25837404.svg)](https://doi.org/10.5281/zenodo.25837404)

Archived at [doi:10.5281/zenodo.25837404](https://doi.org/10.5281/zenodo.25837404).

This repository accompanies the research paper proving the anomalous `s^(5/2)` coupling scaling, one-dimensional quartic-Yukawa Birman-Schwinger norm convergence, and exact upper-gap discrete eigenvalue counting law `1 + n_{> 1/g}(Q R Q)` for two-dimensional tilted massive semi-Dirac fermions near the critical Lifshitz transition along the linear dispersion axis.

## Main results

The three pillars below summarize the operator-norm convergence, spectral counting law, and explicit unit-square bounds established in the paper.

- **Deep-gap Birman-Schwinger reduction.** For `H(t, v) = t(-i \partial_y)I + (-i \partial_x)^2 \sigma_x + (-i \partial_y)\sigma_y + D \sigma_z - v U(x, y)I` with `D > 0`, `|t| < 1`, `s = \sqrt{1 - t^2} -> 0^+`, fixed `z > 0`, and `E = D s - z s^3`, unitary gauge conjugation and anisotropic rescaling `k_x = s^{1/2} q`, `k_y = p - t E / s^2` show that the conjugated operator `s^{5/2} M_{s, E} K_E M_{s, E}^*` converges in operator norm to `(J T_z^{(4)} J^*) \otimes P_\mp`.
- **Finite-part counting law.** Removing the rank-one `z^{-1/4}` ground channel leaves a remainder converging uniformly down to `z = 0` toward the embedded 1D family `R_z -> R` (`R(y, y') = -D h(y) \sqrt{|y - y'|/\pi} h(y')`), whose compression `Q R Q` onto `h^\perp` (`W_y(y) = \int U(x, y)\,dx`, `h = \sqrt{W_y}`) governs the discrete count. Whenever `1/g` is not in the spectrum of `Q R Q`, the upper open-gap count satisfies `N_{(0, D s)}(H(t, g s^{5/2})) = 1 + n_{> 1/g}(Q R Q)` for all sufficiently small `s > 0`, and there are no eigenvalues in `(-D s, 0]`.
- **Unit-square certification.** For `D = 1` and `U = 1_{[0, 1]^2}`, exact squared Hilbert-Schmidt norms `\|R\|_{\mathrm{HS}}^2 = 1/(3\pi) < 1` and `\|Q R Q\|_{\mathrm{HS}}^2 = 13/(75\pi) - 1/24 < 2/144` together with an explicit Rayleigh witness `8(1 - 1/\sqrt{2})/(15\sqrt{\pi}) > 1/12` certify exact counts `1` at `g = 1` and `2` at `g = 12`.

The proof requires compactly supported bounded `U >= 0` of positive integral and positive mass `D > 0`. Threshold resonance values `1/g` in the spectrum of `Q R Q` lie outside the scope of the generic exact-count equality.

## Contents

The repository is organized into the manuscript, companion introduction, Lean 4 formalization, verification scripts, figures, and archived execution receipts listed below.

| Path | What it is |
|:--|:--|
| `paper.md`, `tilted-semi-dirac-2d-lifshitz-finite-part-count.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 project on Mathlib v4.36.0 with `Challenge.lean` |
| `code/` | pure-Python verification, figure generator, and zero-libm C99 certifier |
| `figures/` | the three figures, as PNG |
| `results/` | archived outputs of the checks, C99 builds, and Lean verification |
| `PROVENANCE.md` | how the paper was made and what has not been done |

Each target listed under Verification can be rerun directly from the repository root.

## Verification

Install the Python dependencies (`numpy`, `sympy`, `mpmath`, and `matplotlib`) and rerun any verification target with `make -B`:

```
pip install -r code/requirements.txt
make -B check      # symbolic, mpmath, and 2D/1D Birman-Schwinger verification
make -B c99        # zero-libm C99 rational certifier (-O0 == -O2 == UBSan+ASan, FMA=0)
make -B figures    # redraws the figures
make -B pdf        # needs pandoc, xelatex, and mdtexpdf
make -B lean       # needs elan; downloads the Mathlib cache
```

The Lean 4 project builds without `sorry` and without custom axioms (`propext`, `Classical.choice`, `Quot.sound` only). It verifies the completing-the-square denominator algebra, the `2x2` spin projection identities, the block Schur complement inertia inequalities, and the unit-square rational bounds for `g = 1` and `g = 12`. The zero-libm C99 certifier independently verifies the rational identities and outward `pi` and `\sqrt{2}` brackets with paired mutant rejection. The analytic Birman-Schwinger operator-norm convergence proofs are in the research paper.

## Cite as

Michaël Perreault, *Anomalous Lifshitz Scaling and Nonresonant One-Dimensional Finite-Part Edge Counting for Two-Dimensional Linear-Tilt Massive Semi-Dirac Fermions*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and the Lean project are licensed under the MIT License (`LICENSE`).
