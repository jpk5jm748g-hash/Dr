import Mathlib

/-!
Theorem 11.114.1(a) of Part 11 (manuscript 059): under the ratio constraint
p x ≤ E p (flip x), the mass on {χ_S = 1} is at most E times the mass on {χ_S = -1},
and the character bias is at most λ = (E-1)/(E+1).
-/

namespace P11

theorem flip_mass {α : Type*} [Fintype α] [DecidableEq α]
    (p : α → ℝ) (σ : α ≃ α) (A : Finset α) (hA : ∀ x, x ∈ A ↔ σ x ∉ A)
    (E : ℝ) (hp : ∀ x, p x ≤ E * p (σ x)) :
    ∑ x ∈ A, p x ≤ E * ∑ x ∈ Aᶜ, p x := by
  calc ∑ x ∈ A, p x ≤ ∑ x ∈ A, E * p (σ x) := Finset.sum_le_sum (fun x _ => hp x)
    _ = E * ∑ x ∈ A, p (σ x) := by rw [Finset.mul_sum]
    _ = E * ∑ x ∈ Aᶜ, p x := by
        congr 1
        exact Finset.sum_equiv σ (fun x => by rw [Finset.mem_compl]; exact hA x)
          (fun x _ => rfl)

theorem bias_bound (P Q E : ℝ) (hE : 1 ≤ E) (hP : 0 ≤ P) (hQ : 0 ≤ Q)
    (h1 : P ≤ E * Q) (h2 : Q ≤ E * P) :
    |P - Q| * (E + 1) ≤ (E - 1) * (P + Q) := by
  rcases abs_cases (P - Q) with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h] <;> nlinarith

/-- Combined form: λ-bound for the normalised character mean. -/
theorem bias_lambda (P Q E : ℝ) (hE : 1 ≤ E) (hP : 0 ≤ P) (hQ : 0 ≤ Q)
    (h1 : P ≤ E * Q) (h2 : Q ≤ E * P) (hs : P + Q = 1) :
    |P - Q| ≤ (E - 1) / (E + 1) := by
  have hb := bias_bound P Q E hE hP hQ h1 h2
  rw [hs, mul_one] at hb
  rw [le_div_iff₀ (by linarith)]
  exact hb

end P11
