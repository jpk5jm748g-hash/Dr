/-
Study 20, the rank from the descent.

The descent sequence expresses the rank as the Selmer dimension less the contributions of the
three part of Sha and of the three torsion; with both vanishing the two agree.
-/
import Mathlib

namespace MathR3.Study20

/-- The rank is the Selmer dimension when both correction terms vanish. -/
theorem rank_eq_selmer {sel sha tors rk : ℕ}
    (hseq : sel = rk + sha + tors) (hsha : sha = 0) (htors : tors = 0) : rk = sel := by
  omega

/-- The recorded computation: a Selmer dimension of four with both corrections zero. -/
theorem rank_is_four {rk : ℕ} (hseq : 4 = rk + 0 + 0) : rk = 4 := by omega

end MathR3.Study20
