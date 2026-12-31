import Lake
open Lake DSL

package tilted_semi_dirac where
  leanOptions := #[⟨`autoImplicit, false⟩]

require mathlib from git "https://github.com/leanprover-community/mathlib4" @ "v4.36.0"

@[default_target] lean_lib TiltedSemiDirac
