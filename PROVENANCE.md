# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI)
Priority auditor model family: ChatGPT (OpenAI)

This file records how the paper was developed and verified. The symbolic and numerical checks can be repeated from `code/`, the zero-libm rational certifier from `code/certify_tilted_semi_dirac.c`, and the formal proofs from `lean/`.

## Timeline

The major milestones below summarize the derivation, independent formalization, and cross-family verification leading to version 1.0.

| Date | Step |
|:--|:--|
| 2026-12-30 | Formulation of the anomalous `s^(5/2)` Birman-Schwinger scaling, uniform edge remainder estimates down to `z = 0`, block Schur complement inertia, and unit-square certification. |
| 2026-12-30 | Lean 4.36.0 formalization (`lean/TiltedSemiDirac/`, `lean/Challenge.lean`), zero-libm C99 certifier (`GCC 13.3` and `GCC 15.2`, `-O0 == -O2 == UBSan+ASan`, `FMA=0`), and pure-Python verification. |
| 2026-12-30 | Cross-family adversarial priority audit and independent mathematical refereeing for version 1.0. |

All dates correspond to work in the current archival release.

## Authorship

Human direction and AI tool usage for this manuscript are separated below.

- Idea and mathematical direction: Michaël Perreault.
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`), checked by an independent cross-family referee.

All mathematical statements and archival artifacts remain under the author's responsibility.

## Unformalized-Prose Lemma Inventory

Every analytic proof step not formalized in Lean 4 or certified in C99 is listed below alongside its verification status by the independent referee family.

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Lemma 1 (Essential spectrum and gap spectral flow) | new (building on Weyl and Birman-Schwinger theory) | Analytic unbounded Fourier multiplier compactness, Rellich-Kato branch perturbation, and operator-monotone resolvent flow outside Mathlib | ChatGPT (OpenAI) |
| Lemma 2 & Lemma 3 (Fourier resolvent rescaling part) | new | 2D Fourier transform integral representation and rescaling Jacobian `dk_x dk_y = s^(1/2) dq dp` outside Mathlib (algebraic denominator and endpoint spin identities are formalized in Lean 4) | ChatGPT (OpenAI) |
| Theorem 1 (Deep-gap Birman-Schwinger norm convergence) | new | 2D-to-1D Fourier integral convergence, residue integration, and dominated convergence on `L^2(R^2; C^2)` outside Mathlib | ChatGPT (OpenAI) |
| Lemma 4 (Uniform edge remainder convergence down to `z = 0`) | new | Low-frequency even-symmetrized majorants, high-frequency Plancherel-Schur estimates, and Hilbert-Schmidt limit `R_z -> R` outside Mathlib | ChatGPT (OpenAI) |
| Lemma 5 (Complex & infinite-dimensional Schur projection step) | new | Complex Hilbert-space extension and min-max spectral projection transfer from finite-dimensional positive subspaces (real finite-dimensional quadratic-form congruence and inertia bounds are formalized in Lean 4) | ChatGPT (OpenAI) |
| Theorem 2 (Open-gap finite-part counting law) | new | Infinite-dimensional Weyl perturbation stability and `z -> 0^+` spectral flow transfer outside Mathlib | ChatGPT (OpenAI) |
| Theorem 3 (Integral identity part: squared Hilbert-Schmidt norms of `R` and `Q R Q`, and Rayleigh integral) | new | Double Lebesgue integrals and Beta-function evaluation on `[0, 1]^2` evaluated analytically, checked symbolically in SymPy, and evaluated to high precision in `mpmath`; rational/real bounds are formalized in Lean 4 and C99 | ChatGPT (OpenAI) |

Each row above was verified line-by-line during cross-family mathematical refereeing.

## Cross-Family Adversarial Priority Audit

The priority audit summarized below compares the present proofs against the examined adjacent literature.

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited (proof bodies and intermediate estimates checked): D. Krejčiřík and P. R. S. Antunes (`arXiv:2007.01643`, proof bodies and quadratic-channel threshold estimates) and X. Chen et al. (`arXiv:2510.06591` / `doi:10.1103/8g5x-672v`, quadratic-axis tilted semi-Dirac optical conductivity).
- Scope note: Inspected full proof bodies and intermediate estimates of the cited adjacent literature, not merely title/abstract keyword searches.
- Verdict: CLEAR relative to the examined adjacent literature; no examined prior work establishes the linear-axis `s^(5/2)` Birman-Schwinger scaling, the `z^(-1/4)` rank-one quartic-Yukawa separation, or the `1 + n_{>1/g}(Q R Q)` finite-part counting law.

OpenAlex returned HTTP 429 rate-limit errors during automated literature search, and MathSciNet and Google Scholar were not searched.

## Not done

The remaining limitations of formalization and human review are noted below.

- No human referee has examined the proof.
- The operator-norm convergence, Fourier integral estimates, complex infinite-dimensional spectral transfer, and double integrals are proved analytically in the paper and not formalized in Lean 4.
- Exact threshold resonances `1/g` in `sigma(Q R Q)` are outside the scope of the generic exact-count equality.

The numerical checks test finite-dimensional discretizations on selected potentials and do not constitute analytic proofs.
