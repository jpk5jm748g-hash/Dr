/-
Study 36, the size of a minimal counterexample.

Minimum degree six gives at least 3n edges; Mader's bound for graphs with no seventh complete
minor gives at most 5n - 15.  Combining the two bounds on the edge count bounds n below.
-/
import Mathlib

namespace MathR3.Study36

/-- Combining the two edge counts forces at least eight vertices. -/
theorem vertex_bound {n e : ℕ} (hlow : 3 * n ≤ e) (hhigh : e + 15 ≤ 5 * n) : 8 ≤ n := by
  omega

end MathR3.Study36
