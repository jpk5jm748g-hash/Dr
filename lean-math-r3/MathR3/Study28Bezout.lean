import Mathlib
/-! Study 28, pass 91: in the one handle case the two attaching words have coprime
exponent sums, stated as the Bezout form of a trivial first homology. -/
namespace MathR3.Study28Bezout

theorem coprime_iff_bezout (a b : ℤ) :
    IsCoprime a b ↔ ∃ x y : ℤ, a * x + b * y = 1 := by
  constructor
  · rintro ⟨u, v, huv⟩
    exact ⟨u, v, by linarith [huv]⟩
  · rintro ⟨x, y, hxy⟩
    exact ⟨x, y, by linarith [hxy]⟩

end MathR3.Study28Bezout
