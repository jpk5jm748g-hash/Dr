/- Formal proofs, eighth part: softened threats and lots that nobody has to trust (79.18, 79.19). -/
import Mathlib
open Finset

namespace NWO

/-- Theorem 79.18(i): the demand to stay, if whoever is out is taken back with probability m. -/
theorem softened (g h ρ t δ m V X : ℝ) (hd0 : 0 ≤ δ) (hd1 : δ < 1) (hm0 : 0 ≤ m) (hm1 : m ≤ 1)
    (hV : (1 - δ) * V = g + t) (hX : X = m * V + (1 - m) * (δ * X)) :
    ρ ≤ h + t + δ * (V - X) ↔
      -((1 - δ * (1 - m)) * (h - ρ) + δ * (1 - m) * g) ≤ t := by
  have hp : 0 < 1 - δ * (1 - m) := by nlinarith
  have hx : (1 - δ * (1 - m)) * X = m * V := by linarith
  have key : (1 - δ * (1 - m)) * (h + t + δ * (V - X))
      = (1 - δ * (1 - m)) * h + t + δ * (1 - m) * g := by
    have : (1 - δ * (1 - m)) * (V - X) = (1 - m) * (g + t) := by
      rw [← hV]; linear_combination -hx
    linear_combination δ * this
  constructor
  · intro H
    have := mul_le_mul_of_nonneg_left H hp.le
    rw [key] at this; linarith
  · intro H
    have : (1 - δ * (1 - m)) * ρ ≤ (1 - δ * (1 - m)) * (h + t + δ * (V - X)) := by
      rw [key]; linarith
    exact le_of_mul_le_mul_left this hp

/-- Theorem 79.19(i): whatever the others have written, each result comes from exactly one
number of mine. -/
theorem own_die (M : ℕ) [NeZero M] (b r : ZMod M) :
    (univ.filter (fun u : ZMod M => u + b = r)).card = 1 := by
  rw [Finset.card_eq_one]
  refine ⟨r - b, ?_⟩
  ext u
  simp only [mem_filter, mem_univ, true_and, mem_singleton]
  constructor
  · intro h; rw [← h]; ring
  · intro h; rw [h]; ring
end NWO

#print axioms NWO.softened
#print axioms NWO.own_die
