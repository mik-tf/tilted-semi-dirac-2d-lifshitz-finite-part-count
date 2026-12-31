import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic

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

end TiltedSemiDirac
