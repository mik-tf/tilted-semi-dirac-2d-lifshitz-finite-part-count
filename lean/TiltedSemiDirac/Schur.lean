import Mathlib.LinearAlgebra.Dimension.DivisionRing
import Mathlib.LinearAlgebra.Dimension.RankNullity
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import TiltedSemiDirac.Defs

namespace TiltedSemiDirac

theorem block_schur_congruence {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (hd : 0 < d) (w : E) (R : E →L[ℝ] E) (p : ℝ × E) :
    QBlock d μ w R p = d * (p.1 + inner ℝ w p.2 / d) ^ 2 + QSchur d μ w R p.2 := by
  simp only [QBlock, QSchur]
  have hd_ne : d ≠ 0 := hd.ne'
  field_simp [hd_ne]
  ring

theorem block_schur_inertia_lower {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (hd : 0 < d) (w : E) (R : E →L[ℝ] E)
    (V : Submodule ℝ E) [FiniteDimensional ℝ V]
    (hV : ∀ v ∈ V, v ≠ 0 → 0 < QSchur d μ w R v) :
    ∃ W : Submodule ℝ (ℝ × E),
      Module.finrank ℝ W = 1 + Module.finrank ℝ V ∧
      ∀ p ∈ W, p ≠ 0 → 0 < QBlock d μ w R p := by
  let L : ℝ × V →ₗ[ℝ] ℝ × E :=
    { toFun := fun q => (q.1 - inner ℝ w (q.2 : E) / d, (q.2 : E))
      map_add' := fun q1 q2 => by
        ext
        · simp [inner_add_right, add_div]
          ring
        · simp
      map_smul' := fun r q => by
        ext
        · simp [inner_smul_right, mul_div_assoc]
          ring
        · simp }
  have hL_inj : Function.Injective L := by
    intro q1 q2 hq
    have h2 : (q1.2 : E) = (q2.2 : E) := congrArg Prod.snd hq
    have h2' : q1.2 = q2.2 := Subtype.ext h2
    have h1 : q1.1 - inner ℝ w (q1.2 : E) / d = q2.1 - inner ℝ w (q2.2 : E) / d :=
      congrArg Prod.fst hq
    rw [h2] at h1
    have h1' : q1.1 = q2.1 := by linarith
    exact Prod.ext h1' h2'
  refine ⟨LinearMap.range L, ?_, ?_⟩
  · rw [LinearMap.finrank_range_of_inj hL_inj, Module.finrank_prod, Module.finrank_self]
  · intro p hp hp_ne
    rcases hp with ⟨⟨c, v⟩, rfl⟩
    have hcv_ne : (c, v) ≠ 0 := by
      intro h0
      apply hp_ne
      rw [h0]
      simp
    have hcong := block_schur_congruence d μ hd w R (L (c, v))
    have h_shift : (L (c, v)).1 + inner ℝ w (L (c, v)).2 / d = c := by
      simp [L]
    have hL2 : (L (c, v)).2 = (v : E) := rfl
    rw [h_shift, hL2] at hcong
    rw [hcong]
    by_cases hv : (v : E) = 0
    · have hc_ne : c ≠ 0 := by
        intro hc
        apply hcv_ne
        exact Prod.ext hc (Subtype.ext hv)
      have hv_schur : QSchur d μ w R (v : E) = 0 := by
        simp [QSchur, hv]
      rw [hv_schur, add_zero]
      exact mul_pos hd (sq_pos_of_ne_zero hc_ne)
    · have h1 : 0 ≤ d * c ^ 2 := mul_nonneg hd.le (sq_nonneg c)
      have h2 : 0 < QSchur d μ w R (v : E) := hV (v : E) v.2 hv
      linarith

theorem block_schur_inertia_upper {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (d μ : ℝ) (hd : 0 < d) (w : E) (R : E →L[ℝ] E)
    (W : Submodule ℝ (ℝ × E)) [FiniteDimensional ℝ W]
    (hW : ∀ p ∈ W, p ≠ 0 → 0 < QBlock d μ w R p) :
    ∃ V : Submodule ℝ E,
      Module.finrank ℝ W ≤ 1 + Module.finrank ℝ V ∧
      ∀ v ∈ V, v ≠ 0 → 0 < QSchur d μ w R v := by
  let φ : W →ₗ[ℝ] ℝ :=
    { toFun := fun p => p.1.1 + inner ℝ w p.1.2 / d
      map_add' := fun p1 p2 => by
        simp [inner_add_right, add_div]; ring
      map_smul' := fun r p => by
        simp [inner_smul_right, mul_div_assoc]; ring }
  let K := LinearMap.ker φ
  let π : K →ₗ[ℝ] E :=
    { toFun := fun p => p.1.1.2
      map_add' := fun p1 p2 => rfl
      map_smul' := fun r p => rfl }
  have hπ_inj : Function.Injective π := by
    intro p1 p2 hp
    have h2 : p1.1.1.2 = p2.1.1.2 := hp
    have hp1 : φ p1.1 = 0 := p1.2
    have hp2 : φ p2.1 = 0 := p2.2
    simp only [φ, LinearMap.coe_mk, AddHom.coe_mk] at hp1 hp2
    have h1 : p1.1.1.1 = p2.1.1.1 := by linarith [congrArg (fun x => inner ℝ w x / d) h2]
    exact Subtype.ext (Subtype.ext (Prod.ext h1 h2))
  refine ⟨LinearMap.range π, ?_, ?_⟩
  · have h_rk := Submodule.finrank_quotient_add_finrank K
    have h_eq : Module.finrank ℝ (W ⧸ K) = Module.finrank ℝ (LinearMap.range φ) :=
      (LinearMap.quotKerEquivRange φ).finrank_eq
    have h_rng : Module.finrank ℝ (LinearMap.range φ) ≤ 1 := by
      have hle := Submodule.finrank_le (LinearMap.range φ)
      simpa [Module.finrank_self] using hle
    have h_k : Module.finrank ℝ K = Module.finrank ℝ (LinearMap.range π) :=
      (LinearMap.finrank_range_of_inj hπ_inj).symm
    omega
  · intro v hv hv_ne
    rcases hv with ⟨⟨⟨⟨c, u⟩, huW⟩, hker⟩, rfl⟩
    change 0 < QSchur d μ w R u
    have h_mem_ne : (c, u) ≠ 0 := by
      intro h0
      apply hv_ne
      change u ≠ 0 at hv_ne
      exact congrArg Prod.snd h0
    have h_pos := hW (c, u) huW h_mem_ne
    have hcong := block_schur_congruence d μ hd w R (c, u)
    have h_shift : c + inner ℝ w u / d = 0 := hker
    rw [h_shift] at hcong
    change QBlock d μ w R (c, u) = d * 0 ^ 2 + QSchur d μ w R u at hcong
    linarith

end TiltedSemiDirac
