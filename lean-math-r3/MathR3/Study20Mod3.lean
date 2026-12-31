import Mathlib
/-! Study 20, pass 91: a square prime to three is one modulo three, so a conjectural
quotient congruent to two modulo three is not such a square. -/
namespace MathR3.Study20Mod3

theorem sq_mod_three (k : ℕ) (h : ¬ 3 ∣ k) : k ^ 2 % 3 = 1 := by
  have h0 : k % 3 ≠ 0 := fun hk => h (Nat.dvd_of_mod_eq_zero hk)
  have hlt : k % 3 < 3 := Nat.mod_lt k (by norm_num)
  have hsq : k ^ 2 % 3 = (k % 3) ^ 2 % 3 := by simp [Nat.pow_mod]
  have h12 : k % 3 = 1 ∨ k % 3 = 2 := by omega
  rcases h12 with h1 | h2
  · rw [hsq, h1]; norm_num
  · rw [hsq, h2]; norm_num

theorem two_not_square_prime_to_three (Q : ℕ) (hQ : Q % 3 = 2) :
    ¬ ∃ k, Q = k ^ 2 ∧ ¬ 3 ∣ k := by
  rintro ⟨k, rfl, hk⟩
  rw [sq_mod_three k hk] at hQ
  exact absurd hQ (by norm_num)

end MathR3.Study20Mod3
