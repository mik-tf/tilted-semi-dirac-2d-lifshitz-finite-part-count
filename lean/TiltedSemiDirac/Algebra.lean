import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Real.Pi.Bounds
import TiltedSemiDirac.Defs

namespace TiltedSemiDirac

theorem semi_dirac_completed_square (t D E kx ky s : ℝ)
    (hs2 : s ^ 2 = 1 - t ^ 2) (hs : s ≠ 0) :
    (t * ky - E) ^ 2 - (kx ^ 4 + ky ^ 2 + D ^ 2) =
      -(s ^ 2 * (ky + t * E / s ^ 2) ^ 2 + kx ^ 4 + D ^ 2 - E ^ 2 / s ^ 2) := by
  have hs2_ne : s ^ 2 ≠ 0 := pow_ne_zero 2 hs
  have ht2 : t ^ 2 = 1 - s ^ 2 := by linarith
  field_simp [hs2_ne]
  ring_nf
  rw [ht2]
  ring

theorem semi_dirac_gap_denom_pos (t D E kx ky s : ℝ)
    (_hs2 : s ^ 2 = 1 - t ^ 2) (hs : s ≠ 0) (_hD : 0 < D) (hE : |E| < D * |s|) :
    0 < s ^ 2 * (ky + t * E / s ^ 2) ^ 2 + kx ^ 4 + D ^ 2 - E ^ 2 / s ^ 2 := by
  have hs2_pos : 0 < s ^ 2 := sq_pos_of_ne_zero hs
  have hsq : E ^ 2 < (D * |s|) ^ 2 := by
    nlinarith [sq_abs E, abs_nonneg E, mul_nonneg _hD.le (abs_nonneg s)]
  have hsq' : E ^ 2 < D ^ 2 * s ^ 2 := by
    simpa [mul_pow, sq_abs] using hsq
  have hE_div : E ^ 2 / s ^ 2 < D ^ 2 := (div_lt_iff₀ hs2_pos).mpr hsq'
  have h1 : 0 ≤ s ^ 2 * (ky + t * E / s ^ 2) ^ 2 := mul_nonneg hs2_pos.le (sq_nonneg _)
  have h2 : 0 ≤ kx ^ 4 := by positivity
  linarith

theorem spin_projection_y_sq (t s D : ℝ) (hts : t ^ 2 + s ^ 2 = 1) :
    Bs0 t s D * Bs0 t s D = ((2 * D : ℝ) : ℂ) • Bs0 t s D := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp only [Bs0, sigmaY, sigmaZ, Matrix.mul_apply, Fin.sum_univ_two,
      Matrix.smul_apply, Matrix.sub_apply, Matrix.add_apply, Matrix.one_apply,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul] <;>
    norm_num <;>
    ring_nf <;>
    norm_num [Complex.I_sq]
  all_goals
    have hC : (t : ℂ) ^ 2 + (s : ℂ) ^ 2 = 1 := by exact_mod_cast hts
    first
      | linear_combination (2 * (D : ℂ) ^ 2) * hC
      | linear_combination ((D : ℂ) ^ 2) * hC

theorem spin_projection_y_pos_limit (D : ℝ) :
    Bs0 1 0 D = ((2 * D : ℝ) : ℂ) • Pminus := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Bs0, Pminus, sigmaY, sigmaZ, smul_eq_mul] <;> ring

theorem spin_projection_y_neg_limit (D : ℝ) :
    Bs0 (-1) 0 D = ((2 * D : ℝ) : ℂ) • Pplus := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Bs0, Pplus, sigmaY, sigmaZ, smul_eq_mul] <;> ring

end TiltedSemiDirac
