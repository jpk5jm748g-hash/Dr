import Mathlib
/-! Study 20, pass 91: a square prime to three is one modulo three, so a value
congruent to two modulo three is not such a square. -/
namespace MathR3.Study20Mod3

theorem sq_mod_three (k : ℕ) (h : ¬ 3 ∣ k) : k ^ 2 % 3 = 1 := by
  have h3 : k % 3 = 1 ∨ k % 3 = 2 := by
    have := Nat.mod_lt k (show 0 < 3 by norm_num)
    interval_cases hk : k % 3
    · exact absurd (Nat.dvd_of_mod_eq_zero hk) h
    · exact Or.inl rfl
    · exact Or.inr rfl
  have : k ^ 2 % 3 = (k % 3) ^ 2 % 3 := by
    simp [Nat.pow_mod]
  rcases h3 with h1 | h2 <;> simp [this, h1, h2]

theorem two_not_sq_mod_three (Q : ℕ) (h : ¬ 3 ∣ Q) (hQ : Q % 3 = 2) :
    ¬ ∃ k, Q = k ^ 2 ∧ ¬ 3 ∣ k := by
  rintro ⟨k, rfl, hk⟩
  rw [sq_mod_three k hk] at hQ
  exact absurd hQ (by norm_num)

end MathR3.Study20Mod3
