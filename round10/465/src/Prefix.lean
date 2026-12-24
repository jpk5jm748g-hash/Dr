theorem prefix_safe (P : Nat → Prop) (h0 : P 0) (hs : ∀ n, P n → P (n+1)) : ∀ n, P n := by
  intro n
  induction n with
  | zero => exact h0
  | succ n ih => exact hs n ih
