import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Basic

namespace TiltedSemiDirac

noncomputable def sigmaY : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, -Complex.I; Complex.I, 0]

noncomputable def sigmaZ : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 0; 0, -1]

noncomputable def Bs0 (t s D : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (D : ℂ) • (1 - (t : ℂ) • sigmaY + (s : ℂ) • sigmaZ)

noncomputable def Pminus : Matrix (Fin 2) (Fin 2) ℂ :=
  ((1 / 2 : ℂ)) • (1 - sigmaY)

noncomputable def Pplus : Matrix (Fin 2) (Fin 2) ℂ :=
  ((1 / 2 : ℂ)) • (1 + sigmaY)

noncomputable def QBlock {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (w : E) (R : E →L[ℝ] E) (p : ℝ × E) : ℝ :=
  d * p.1 ^ 2 + 2 * p.1 * inner ℝ w p.2 + inner ℝ p.2 (R p.2) - μ * ‖p.2‖ ^ 2

noncomputable def QSchur {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (w : E) (R : E →L[ℝ] E) (v : E) : ℝ :=
  inner ℝ v (R v) - (1 / d) * (inner ℝ w v) ^ 2 - μ * ‖v‖ ^ 2

theorem semi_dirac_completed_square (t D E kx ky s : ℝ)
    (hs2 : s ^ 2 = 1 - t ^ 2) (hs : s ≠ 0) :
    (t * ky - E) ^ 2 - (kx ^ 4 + ky ^ 2 + D ^ 2) =
      -(s ^ 2 * (ky + t * E / s ^ 2) ^ 2 + kx ^ 4 + D ^ 2 - E ^ 2 / s ^ 2) := by
  sorry

theorem semi_dirac_gap_denom_pos (t D E kx ky s : ℝ)
    (hs2 : s ^ 2 = 1 - t ^ 2) (hs : s ≠ 0) (hD : 0 < D) (hE : |E| < D * |s|) :
    0 < s ^ 2 * (ky + t * E / s ^ 2) ^ 2 + kx ^ 4 + D ^ 2 - E ^ 2 / s ^ 2 := by
  sorry

theorem spin_projection_y_sq (t s D : ℝ) (hts : t ^ 2 + s ^ 2 = 1) :
    Bs0 t s D * Bs0 t s D = ((2 * D : ℝ) : ℂ) • Bs0 t s D := by
  sorry

theorem spin_projection_y_pos_limit (D : ℝ) :
    Bs0 1 0 D = ((2 * D : ℝ) : ℂ) • Pminus := by
  sorry

theorem spin_projection_y_neg_limit (D : ℝ) :
    Bs0 (-1) 0 D = ((2 * D : ℝ) : ℂ) • Pplus := by
  sorry

theorem block_schur_congruence {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (hd : 0 < d) (w : E) (R : E →L[ℝ] E) (p : ℝ × E) :
    QBlock d μ w R p = d * (p.1 + inner ℝ w p.2 / d) ^ 2 + QSchur d μ w R p.2 := by
  sorry

theorem block_schur_inertia_lower {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (hd : 0 < d) (w : E) (R : E →L[ℝ] E)
    (V : Submodule ℝ E) [FiniteDimensional ℝ V]
    (hV : ∀ v ∈ V, v ≠ 0 → 0 < QSchur d μ w R v) :
    ∃ W : Submodule ℝ (ℝ × E),
      Module.finrank ℝ W = 1 + Module.finrank ℝ V ∧
      ∀ p ∈ W, p ≠ 0 → 0 < QBlock d μ w R p := by
  sorry

theorem block_schur_inertia_upper {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (hd : 0 < d) (w : E) (R : E →L[ℝ] E)
    (W : Submodule ℝ (ℝ × E)) [FiniteDimensional ℝ W]
    (hW : ∀ p ∈ W, p ≠ 0 → 0 < QBlock d μ w R p) :
    ∃ V : Submodule ℝ E,
      Module.finrank ℝ W ≤ 1 + Module.finrank ℝ V ∧
      ∀ v ∈ V, v ≠ 0 → 0 < QSchur d μ w R v := by
  sorry

theorem unit_square_hs_lt_one :
    1 / (3 * Real.pi) < 1 ∧ 1 / Real.sqrt (3 * Real.pi) < 1 := by
  sorry

theorem unit_square_rayleigh_gt_one_twelfth :
    (1 : ℝ) / 12 < 8 * (1 - 1 / Real.sqrt 2) / (15 * Real.sqrt Real.pi) := by
  sorry

theorem unit_square_qrq_hs_lt_two_over_144 :
    13 / (75 * Real.pi) - 1 / 24 < (2 : ℝ) / 144 := by
  sorry

end TiltedSemiDirac
