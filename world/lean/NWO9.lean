/- Formal proofs, ninth part: shifting alliances and a lot without a keeper (79.22, 79.23). -/
import Mathlib
open Finset

namespace NWO

/-- Theorem 79.22(iii): the demands cannot be met. t i is what i receives in the second year. -/
theorem two_alliances (t1 t2 t3 : ℝ) (h1 : t1 ≤ 0) (h : t2 + t3 ≤ 1) :
    ¬ (1 ≤ t1 + t2 ∧ 1 ≤ t1 + t3) := by
  rintro ⟨a, b⟩; linarith

/-- Theorem 79.23(i): whatever is done before and after my shuffle, every bundle comes to the
place p in equally many of my orders. -/
theorem bundles (M : ℕ) (τ ρ : Equiv.Perm (Fin M)) (p r r' : Fin M) :
    (univ.filter (fun σ : Equiv.Perm (Fin M) => τ (σ (ρ p)) = r)).card
      = (univ.filter (fun σ : Equiv.Perm (Fin M) => τ (σ (ρ p)) = r')).card := by
  apply Finset.card_bij (fun σ _ => τ⁻¹ * Equiv.swap r r' * τ * σ)
  · intro σ h
    simp only [mem_filter, mem_univ, true_and] at h ⊢
    simp [Equiv.Perm.mul_apply, h]
  · intro a _ b _ h
    exact mul_left_cancel h
  · intro σ h
    simp only [mem_filter, mem_univ, true_and] at h
    refine ⟨τ⁻¹ * Equiv.swap r r' * τ * σ, ?_, ?_⟩
    · simp only [mem_filter, mem_univ, true_and]
      simp [Equiv.Perm.mul_apply, h]
    · ext x
      simp [Equiv.Perm.mul_apply]
end NWO

#print axioms NWO.two_alliances
#print axioms NWO.bundles
