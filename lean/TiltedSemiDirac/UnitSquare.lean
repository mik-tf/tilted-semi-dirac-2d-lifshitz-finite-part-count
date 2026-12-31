import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Real.Pi.Bounds

namespace TiltedSemiDirac

theorem unit_square_hs_lt_one :
    1 / (3 * Real.pi) < 1 ∧ 1 / Real.sqrt (3 * Real.pi) < 1 := by
  have hpi : (3 : ℝ) < Real.pi := Real.pi_gt_three
  have h3pi : (1 : ℝ) < 3 * Real.pi := by linarith
  have h1 : 1 / (3 * Real.pi) < 1 := (div_lt_one (by positivity)).mpr h3pi
  have hsqrt : (1 : ℝ) < Real.sqrt (3 * Real.pi) := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (by norm_num) h3pi
  have h2 : 1 / Real.sqrt (3 * Real.pi) < 1 := (div_lt_one (by positivity)).mpr hsqrt
  exact ⟨h1, h2⟩

theorem unit_square_rayleigh_gt_one_twelfth :
    (1 : ℝ) / 12 < 8 * (1 - 1 / Real.sqrt 2) / (15 * Real.sqrt Real.pi) := by
  have hpi_lt : Real.pi < 22 / 7 := by
    have h := Real.pi_lt_d4
    linarith
  have hpi_pos : 0 < Real.pi := Real.pi_pos
  have hs2_gt : (7 : ℝ) / 5 < Real.sqrt 2 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  have hs2_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have h_inv_s2 : 1 / Real.sqrt 2 < 5 / 7 := by
    rw [div_lt_iff₀ hs2_pos]
    linarith
  have h_num_gt : (16 : ℝ) / 7 < 8 * (1 - 1 / Real.sqrt 2) := by linarith
  have h_sqrt_pi_lt : Real.sqrt Real.pi < Real.sqrt (22 / 7) :=
    Real.sqrt_lt_sqrt hpi_pos.le hpi_lt
  have h_den_pos : 0 < 15 * Real.sqrt Real.pi := by positivity
  have h_den_lt : 15 * Real.sqrt Real.pi < 15 * Real.sqrt (22 / 7) := by linarith
  have h_frac_step : (16 : ℝ) / 7 / (15 * Real.sqrt (22 / 7)) <
      8 * (1 - 1 / Real.sqrt 2) / (15 * Real.sqrt Real.pi) := by
    rw [div_lt_div_iff₀ (by positivity) h_den_pos]
    nlinarith
  have h_sq : ((15 : ℝ) * Real.sqrt (22 / 7)) ^ 2 < (12 * (16 / 7)) ^ 2 := by
    have hsq22 : Real.sqrt (22 / 7) ^ 2 = 22 / 7 := Real.sq_sqrt (by norm_num)
    calc ((15 : ℝ) * Real.sqrt (22 / 7)) ^ 2
        = 225 * (Real.sqrt (22 / 7) ^ 2) := by ring
      _ = 225 * (22 / 7) := by rw [hsq22]
      _ < (12 * (16 / 7)) ^ 2 := by norm_num
  have h_base : (15 : ℝ) * Real.sqrt (22 / 7) < 12 * (16 / 7) := by
    nlinarith [Real.sqrt_nonneg (22 / 7)]
  have h_one_twelfth : (1 : ℝ) / 12 < (16 / 7) / (15 * Real.sqrt (22 / 7)) := by
    rw [div_lt_div_iff₀ (by norm_num) (by positivity)]
    linarith
  linarith

theorem unit_square_qrq_hs_lt_two_over_144 :
    13 / (75 * Real.pi) - 1 / 24 < (2 : ℝ) / 144 := by
  have hpi_gt : (78 : ℝ) / 25 < Real.pi := by
    have h := Real.pi_gt_d4
    linarith
  have hmul : (234 : ℝ) < 75 * Real.pi := by linarith
  have hdiv : 13 / (75 * Real.pi) < (1 : ℝ) / 18 := by
    rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
    linarith
  linarith

end TiltedSemiDirac
