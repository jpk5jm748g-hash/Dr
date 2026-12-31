/-
Study 23, the plane Jacobian item.

In the range where the two degrees share a proper common factor, both leading forms are
powers of one form h.  The Jacobian of two functions of h then vanishes identically, so
the Jacobian condition is invisible at the top degree and must be carried by the next
layer of the expansion.  The computation is a two-line cancellation.
-/
import Mathlib.Tactic.Ring
import Mathlib.Tactic

namespace MathR3.Study23

variable {R : Type*} [CommRing R]

/-- The Jacobian of a pair, written through its partial derivatives. -/
def J (ux uy vx vy : R) : R := ux * vy - uy * vx

/-- If both arguments are functions of the same `h`, so that their partials are
`A * hx, A * hy` and `B * hx, B * hy`, the Jacobian vanishes identically. -/
theorem jacobian_of_common_factor (A B hx hy : R) :
    J (A * hx) (A * hy) (B * hx) (B * hy) = 0 := by
  unfold J; ring

/-- The surviving part is bilinear in the next layer, which is the one linear condition
the supplement records. -/
theorem next_layer (A B hx hy gx gy fx fy : R) :
    J (A * hx) (A * hy) gx gy + J fx fy (B * hx) (B * hy)
      = A * (hx * gy - hy * gx) + B * (fx * hy - fy * hx) := by
  unfold J; ring

end MathR3.Study23
