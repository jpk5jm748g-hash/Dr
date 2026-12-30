/- Formal proofs, second part: Arrow, Sen, the bowl of history, repetitions, the worst off. -/
import Mathlib
open Finset

namespace NWO

section arrow
variable {n : ℕ} {A : Type} [DecidableEq A]

/-- The worths a, b, c for the options x, y, z and 0 for all others. -/
def mk (x y z : A) (a b c : ℝ) : A → ℝ :=
  fun t => if t = x then a else if t = y then b else if t = z then c else 0

theorem mk1 (x y z : A) (a b c : ℝ) : mk x y z a b c x = a := by simp [mk]
theorem mk2 (x y z : A) (a b c : ℝ) (h : y ≠ x) : mk x y z a b c y = b := by simp [mk, h]
theorem mk3 (x y z : A) (a b c : ℝ) (h : z ≠ x) (h' : z ≠ y) : mk x y z a b c z = c := by
  simp [mk, h, h']

/-- C carries x over y. -/
def Dec (R : (Fin n → A → ℝ) → A → A → Prop) (C : Finset (Fin n)) (x y : A) : Prop :=
  ∀ P, (∀ i ∈ C, P i y < P i x) → (∀ i, i ∉ C → P i x < P i y) → ¬ R P y x

/-- C carries x over y strongly. -/
def Str (R : (Fin n → A → ℝ) → A → A → Prop) (C : Finset (Fin n)) (x y : A) : Prop :=
  ∀ P, (∀ i ∈ C, P i y < P i x) → ¬ R P y x

variable (R : (Fin n → A → ℝ) → A → A → Prop)
  (tot : ∀ P x y, R P x y ∨ R P y x)
  (tr : ∀ P x y z, R P x y → R P y z → R P x z)
  (una : ∀ P x y, (∀ i, P i y < P i x) → ¬ R P y x)
  (iia : ∀ P Q x y, (∀ i, (P i x < P i y ↔ Q i x < Q i y) ∧ (P i y < P i x ↔ Q i y < Q i x)) →
    (R P x y ↔ R Q x y))

include tot tr una iia

theorem expand1 (C : Finset (Fin n)) (x y z : A) (hyx : y ≠ x) (hzx : z ≠ x) (hzy : z ≠ y)
    (h : Dec R C x y) : Str R C x z := by
  intro P hP hc
  let Q : Fin n → A → ℝ := fun i =>
    if i ∈ C then mk x y z 3 2 1 else mk x y z (P i x) (max (P i x) (P i z) + 1) (P i z)
  have e1 : ¬ R Q y x := by
    apply h
    · intro i hi
      simp only [Q, hi, if_true, mk1, mk2 x y z _ _ _ hyx]; norm_num
    · intro i hi
      simp only [Q, hi, if_false, mk1, mk2 x y z _ _ _ hyx]
      have := le_max_left (P i x) (P i z); linarith
  have e2 : ¬ R Q z y := by
    apply una
    intro i
    by_cases hi : i ∈ C
    · simp only [Q, hi, if_true, mk3 x y z _ _ _ hzx hzy, mk2 x y z _ _ _ hyx]; norm_num
    · simp only [Q, hi, if_false, mk3 x y z _ _ _ hzx hzy, mk2 x y z _ _ _ hyx]
      have := le_max_right (P i x) (P i z); linarith
  have e3 : R Q z x := by
    refine (iia P Q z x ?_).mp hc
    intro i
    by_cases hi : i ∈ C
    · have := hP i hi
      simp only [Q, hi, if_true, mk3 x y z _ _ _ hzx hzy, mk1]
      constructor
      · constructor <;> intro _ <;> first | assumption | norm_num
      · constructor
        · intro h'; linarith
        · intro h'; norm_num at h'
    · simp only [Q, hi, if_false, mk3 x y z _ _ _ hzx hzy, mk1, and_self]
  have e4 : R Q y z := (tot Q y z).resolve_right e2
  exact e1 (tr Q y z x e4 e3)

theorem expand2 (C : Finset (Fin n)) (x y z : A) (hyx : y ≠ x) (hzx : z ≠ x) (hzy : z ≠ y)
    (h : Dec R C x y) : Str R C z y := by
  intro P hP hc
  let Q : Fin n → A → ℝ := fun i =>
    if i ∈ C then mk x y z 2 1 3 else mk x y z (min (P i y) (P i z) - 1) (P i y) (P i z)
  have e1 : ¬ R Q y x := by
    apply h
    · intro i hi
      simp only [Q, hi, if_true, mk1, mk2 x y z _ _ _ hyx]; norm_num
    · intro i hi
      simp only [Q, hi, if_false, mk1, mk2 x y z _ _ _ hyx]
      have := min_le_left (P i y) (P i z); linarith
  have e2 : ¬ R Q x z := by
    apply una
    intro i
    by_cases hi : i ∈ C
    · simp only [Q, hi, if_true, mk3 x y z _ _ _ hzx hzy, mk1]; norm_num
    · simp only [Q, hi, if_false, mk3 x y z _ _ _ hzx hzy, mk1]
      have := min_le_right (P i y) (P i z); linarith
  have e3 : R Q y z := by
    refine (iia P Q y z ?_).mp hc
    intro i
    by_cases hi : i ∈ C
    · have := hP i hi
      simp only [Q, hi, if_true, mk3 x y z _ _ _ hzx hzy, mk2 x y z _ _ _ hyx]
      constructor
      · constructor <;> intro _ <;> first | assumption | norm_num
      · constructor
        · intro h'; linarith
        · intro h'; norm_num at h'
    · simp only [Q, hi, if_false, mk3 x y z _ _ _ hzx hzy, mk2 x y z _ _ _ hyx, and_self]
  have e4 : R Q z x := (tot Q z x).resolve_right e2
  exact e1 (tr Q y z x e3 e4)

omit tot tr una iia in
theorem Str.dec {R : (Fin n → A → ℝ) → A → A → Prop} {C : Finset (Fin n)} {x y : A}
    (h : Str R C x y) : Dec R C x y := fun P h1 _ => h P h1

theorem all_pairs (third : ∀ a b : A, ∃ c, c ≠ a ∧ c ≠ b) (C : Finset (Fin n)) (x y : A)
    (hxy : y ≠ x) (h : Dec R C x y) : ∀ a b, b ≠ a → Str R C a b := by
  have s1 : ∀ b, b ≠ x → Str R C x b := by
    intro b hb
    by_cases hby : b = y
    · subst hby
      obtain ⟨z, hz1, hz2⟩ := third x b
      have t := expand1 R tot tr una iia C x b z hxy hz1 hz2 h
      exact expand1 R tot tr una iia C x z b hz1 hb hz2.symm t.dec
    · exact expand1 R tot tr una iia C x y b hxy hb hby h
  intro a b hba
  by_cases hax : a = x
  · subst hax; exact s1 b hba
  · by_cases hbx : b = x
    · subst hbx
      obtain ⟨c, hc1, hc2⟩ := third a b
      have t := expand2 R tot tr una iia C b c a hc2 hax hc1.symm (s1 c hc2).dec
      exact expand1 R tot tr una iia C a c b hc1 hba hc2.symm t.dec
    · exact expand2 R tot tr una iia C x b a hbx hax hba.symm (s1 b hbx).dec

theorem shrink (third : ∀ a b : A, ∃ c, c ≠ a ∧ c ≠ b) (x y z : A) (hyx : y ≠ x) (hzx : z ≠ x)
    (hzy : z ≠ y) (C : Finset (Fin n)) :
    C.Nonempty → (∀ a b, b ≠ a → Str R C a b) → ∃ d, ∀ a b, b ≠ a → Str R {d} a b := by
  refine Finset.induction_on C ?_ ?_
  · intro h; exact absurd h (by simp)
  · intro d C' hd ih _ hall
    by_cases hC' : C'.Nonempty
    · let Q : Fin n → A → ℝ := fun i =>
        if i = d then mk x y z 3 2 1 else if i ∈ C' then mk x y z 1 3 2 else mk x y z 2 1 3
      have q0 : Q d = mk x y z 3 2 1 := by simp [Q]
      have q1 : ∀ i, i ∈ C' → Q i = mk x y z 1 3 2 := by
        intro i hi
        have : i ≠ d := fun e => hd (e ▸ hi)
        simp [Q, this, hi]
      have q2 : ∀ i, i ≠ d → i ∉ C' → Q i = mk x y z 2 1 3 := by
        intro i h1 h2; simp [Q, h1, h2]
      have e1 : ¬ R Q z y := by
        apply hall y z hzy
        intro i hi
        rcases Finset.mem_insert.mp hi with h | h
        · subst h; rw [q0, mk3 x y z _ _ _ hzx hzy, mk2 x y z _ _ _ hyx]; norm_num
        · rw [q1 i h, mk3 x y z _ _ _ hzx hzy, mk2 x y z _ _ _ hyx]; norm_num
      by_cases hzx' : R Q z x
      · have e2 : ¬ R Q x y := fun h => e1 (tr Q z x y hzx' h)
        have hdec : Dec R C' y x := by
          intro P h1 h2 hc
          apply e2
          refine (iia P Q x y ?_).mp hc
          intro i
          by_cases hid : i = d
          · subst hid
            have := h2 i hd
            rw [q0, mk1, mk2 x y z _ _ _ hyx]
            constructor
            · constructor
              · intro h'; linarith
              · intro h'; norm_num at h'
            · constructor <;> intro _ <;> first | assumption | norm_num
          · by_cases hiC : i ∈ C'
            · have := h1 i hiC
              rw [q1 i hiC, mk1, mk2 x y z _ _ _ hyx]
              constructor
              · constructor <;> intro _ <;> first | assumption | norm_num
              · constructor
                · intro h'; linarith
                · intro h'; norm_num at h'
            · have := h2 i hiC
              rw [q2 i hid hiC, mk1, mk2 x y z _ _ _ hyx]
              constructor
              · constructor
                · intro h'; linarith
                · intro h'; norm_num at h'
              · constructor <;> intro _ <;> first | assumption | norm_num
        exact ih hC' (all_pairs R tot tr una iia third C' y x hyx.symm hdec)
      · have hdec : Dec R {d} x z := by
          intro P h1 h2 hc
          apply hzx'
          refine (iia P Q z x ?_).mp hc
          intro i
          by_cases hid : i = d
          · subst hid
            have := h1 i (Finset.mem_singleton_self _)
            rw [q0, mk1, mk3 x y z _ _ _ hzx hzy]
            constructor
            · constructor <;> intro _ <;> first | assumption | norm_num
            · constructor
              · intro h'; linarith
              · intro h'; norm_num at h'
          · have := h2 i (by simpa using hid)
            by_cases hiC : i ∈ C'
            · rw [q1 i hiC, mk1, mk3 x y z _ _ _ hzx hzy]
              constructor
              · constructor
                · intro h'; linarith
                · intro h'; norm_num at h'
              · constructor <;> intro _ <;> first | assumption | norm_num
            · rw [q2 i hid hiC, mk1, mk3 x y z _ _ _ hzx hzy]
              constructor
              · constructor
                · intro h'; linarith
                · intro h'; norm_num at h'
              · constructor <;> intro _ <;> first | assumption | norm_num
        exact ⟨d, all_pairs R tot tr una iia third {d} x z hzx hdec⟩
    · have : C' = ∅ := Finset.not_nonempty_iff_eq_empty.mp hC'
      subst this
      exact ⟨d, by simpa using hall⟩

/-- 74.9 Arrow's theorem, for rankings with ties allowed: there is a dictator. -/
theorem arrow (hn : 0 < n) (x y z : A) (hyx : y ≠ x) (hzx : z ≠ x) (hzy : z ≠ y) :
    ∃ d, ∀ P a b, P d b < P d a → ¬ R P b a := by
  have third : ∀ a b : A, ∃ c, c ≠ a ∧ c ≠ b := by
    intro a b
    by_cases h1 : x ≠ a ∧ x ≠ b
    · exact ⟨x, h1⟩
    by_cases h2 : y ≠ a ∧ y ≠ b
    · exact ⟨y, h2⟩
    refine ⟨z, ?_⟩
    constructor
    · intro h; subst h
      have hxb : x = b := by by_contra hh; exact h1 ⟨hzx.symm, hh⟩
      have hyb : y = b := by by_contra hh; exact h2 ⟨hzy.symm, hh⟩
      exact hyx (hyb.trans hxb.symm)
    · intro h; subst h
      have hxa : x = a := by by_contra hh; exact h1 ⟨hh, hzx.symm⟩
      have hya : y = a := by by_contra hh; exact h2 ⟨hh, hzy.symm⟩
      exact hyx (hya.trans hxa.symm)
  have hne : (univ : Finset (Fin n)).Nonempty := ⟨⟨0, hn⟩, mem_univ _⟩
  obtain ⟨d, hd⟩ := shrink R tot tr una iia third x y z hyx hzx hzy univ hne
    (fun a b _ P h => una P a b (fun i => h i (mem_univ i)))
  refine ⟨d, fun P a b h => hd a b ?_ P ?_⟩
  · intro e; subst e; exact lt_irrefl _ h
  · intro i hi; rw [Finset.mem_singleton.mp hi]; exact h

end arrow

section sen
variable {A : Type} [DecidableEq A]

/-- Person i has the options a and b in his own hands. -/
def Own (c : (Fin 2 → A → ℝ) → A) (i : Fin 2) (a b : A) : Prop :=
  ∀ P, (P i b < P i a → c P ≠ b) ∧ (P i a < P i b → c P ≠ a)

theorem Own.symm {c : (Fin 2 → A → ℝ) → A} {i : Fin 2} {a b : A} (h : Own c i a b) :
    Own c i b a := fun P => ⟨(h P).2, (h P).1⟩

variable (c : (Fin 2 → A → ℝ) → A)
  (par : ∀ P x y, (∀ i, P i y < P i x) → c P ≠ y)
include par

theorem sen_shared (x y z : A) (hyx : y ≠ x) (hzx : z ≠ x) (hzy : z ≠ y)
    (h0 : Own c 0 x z) (h1 : Own c 1 y z) : False := by
  let P : Fin 2 → A → ℝ := ![mk x y z 2 1 3, mk x y z 3 2 1]
  have p0 : P 0 = mk x y z 2 1 3 := rfl
  have p1 : P 1 = mk x y z 3 2 1 := rfl
  have a1 : c P ≠ x := by
    apply (h0 P).2; rw [p0, mk1, mk3 x y z _ _ _ hzx hzy]; norm_num
  have a2 : c P ≠ z := by
    apply (h1 P).1; rw [p1, mk2 x y z _ _ _ hyx, mk3 x y z _ _ _ hzx hzy]; norm_num
  have a3 : c P ≠ y := by
    apply par P x y; intro i; fin_cases i
    · show P 0 y < P 0 x; rw [p0, mk1, mk2 x y z _ _ _ hyx]; norm_num
    · show P 1 y < P 1 x; rw [p1, mk1, mk2 x y z _ _ _ hyx]; norm_num
  apply par P x (c P) _ rfl
  intro i
  have q : ∀ u v w : ℝ, mk x y z u v w (c P) = 0 := by intro u v w; simp [mk, a1, a2, a3]
  fin_cases i
  · show P 0 (c P) < P 0 x; rw [p0, q, mk1]; norm_num
  · show P 1 (c P) < P 1 x; rw [p1, q, mk1]; norm_num

def mk4 (x y z w : A) (a b c d : ℝ) : A → ℝ :=
  fun t => if t = x then a else if t = y then b else if t = z then c else if t = w then d else 0

theorem sen_apart (x y z w : A) (hyx : y ≠ x) (hzx : z ≠ x) (hzy : z ≠ y) (hwx : w ≠ x)
    (hwy : w ≠ y) (hwz : w ≠ z) (h0 : Own c 0 x y) (h1 : Own c 1 z w) : False := by
  let P : Fin 2 → A → ℝ := ![mk4 x y z w 3 2 1 4, mk4 x y z w 1 4 3 2]
  have p0 : P 0 = mk4 x y z w 3 2 1 4 := rfl
  have p1 : P 1 = mk4 x y z w 1 4 3 2 := rfl
  have vx : ∀ a b c d : ℝ, mk4 x y z w a b c d x = a := by intros; simp [mk4]
  have vy : ∀ a b c d : ℝ, mk4 x y z w a b c d y = b := by intros; simp [mk4, hyx]
  have vz : ∀ a b c d : ℝ, mk4 x y z w a b c d z = c := by intros; simp [mk4, hzx, hzy]
  have vw : ∀ a b c d : ℝ, mk4 x y z w a b c d w = d := by intros; simp [mk4, hwx, hwy, hwz]
  have a1 : c P ≠ y := by apply (h0 P).1; rw [p0, vx, vy]; norm_num
  have a2 : c P ≠ w := by apply (h1 P).1; rw [p1, vz, vw]; norm_num
  have a3 : c P ≠ x := by
    apply par P w x; intro i; fin_cases i
    · show P 0 x < P 0 w; rw [p0, vx, vw]; norm_num
    · show P 1 x < P 1 w; rw [p1, vx, vw]; norm_num
  have a4 : c P ≠ z := by
    apply par P y z; intro i; fin_cases i
    · show P 0 z < P 0 y; rw [p0, vz, vy]; norm_num
    · show P 1 z < P 1 y; rw [p1, vz, vy]; norm_num
  apply par P x (c P) _ rfl
  intro i
  have q : ∀ u v s t : ℝ, mk4 x y z w u v s t (c P) = 0 := by
    intros; simp [mk4, a1, a2, a3, a4]
  fin_cases i
  · show P 0 (c P) < P 0 x; rw [p0, q, vx]; norm_num
  · show P 1 (c P) < P 1 x; rw [p1, q, vx]; norm_num

theorem sen_same (x y : A) (hyx : y ≠ x) (h0 : Own c 0 x y) (h1 : Own c 1 x y) : False := by
  let P : Fin 2 → A → ℝ := ![mk x y x 2 1 0, mk x y x 1 2 0]
  have p0 : P 0 = mk x y x 2 1 0 := rfl
  have p1 : P 1 = mk x y x 1 2 0 := rfl
  have a1 : c P ≠ y := by apply (h0 P).1; rw [p0, mk1, mk2 x y x _ _ _ hyx]; norm_num
  have a2 : c P ≠ x := by apply (h1 P).2; rw [p1, mk1, mk2 x y x _ _ _ hyx]; norm_num
  apply par P x (c P) _ rfl
  intro i
  have q : ∀ u v w : ℝ, mk x y x u v w (c P) = 0 := by intro u v w; simp [mk, a1, a2]
  fin_cases i
  · show P 0 (c P) < P 0 x; rw [p0, q, mk1]; norm_num
  · show P 1 (c P) < P 1 x; rw [p1, q, mk1]; norm_num

/-- 75.4 Sen's theorem for two people and any options. -/
theorem sen (x y z w : A) (hxy : y ≠ x) (hzw : w ≠ z) (h0 : Own c 0 x y) (h1 : Own c 1 z w) :
    False := by
  by_cases a : z = x
  · subst a
    by_cases b : w = y
    · subst b; exact sen_same c par z w hxy h0 h1
    · exact sen_shared c par y w z b hxy.symm hzw.symm h0.symm h1.symm
  · by_cases b : z = y
    · subst b
      by_cases d : w = x
      · subst d; exact sen_same c par w z hxy h0 h1.symm
      · exact sen_shared c par x w z d a hzw.symm h0 h1.symm
    · by_cases d : w = x
      · subst d; exact sen_shared c par y z w b hxy.symm hzw h0.symm h1
      · by_cases e : w = y
        · subst e; exact sen_shared c par x z w a hxy hzw h0 h1
        · exact sen_apart c par x y z w hxy a b d e hzw h0 h1
end sen

/-- The bowl of 76.8: after r red and b blue draws; true stands for red. -/
def bowl : ℕ → ℕ → List Bool → ℚ
  | _, _, [] => 1
  | r, b, true :: l => ((r:ℚ) + 1) / (r + b + 2) * bowl (r+1) b l
  | r, b, false :: l => ((b:ℚ) + 1) / (r + b + 2) * bowl r (b+1) l

/-- 76.8(i) The probability of a sequence depends only on the number of red draws. -/
theorem bowl_formula (l : List Bool) : ∀ r b : ℕ,
    bowl r b l * ((r.factorial : ℚ) * b.factorial *
      (r + b + 1 + (l.count true + l.count false)).factorial)
    = (r + l.count true).factorial * (b + l.count false).factorial * (r + b + 1).factorial := by
  induction l with
  | nil => intro r b; simp [bowl]
  | cons a l ih =>
    intro r b
    cases a with
    | true =>
      have h := ih (r+1) b
      have e1 : (true :: l).count true = l.count true + 1 := by simp
      have e2 : (true :: l).count false = l.count false := by simp
      have e3 : r + b + 1 + (l.count true + 1 + l.count false)
          = r + 1 + b + 1 + (l.count true + l.count false) := by ring
      have e4 : r + (l.count true + 1) = r + 1 + l.count true := by ring
      have e5 : r + 1 + b + 1 = (r + b + 1) + 1 := by ring
      rw [e1, e2, e3, e4]
      have f1 : ((r+1).factorial : ℚ) = (r+1) * r.factorial := by
        rw [Nat.factorial_succ]; push_cast; ring
      have f2 : ((r + 1 + b + 1).factorial : ℚ) = (r + b + 2) * (r + b + 1).factorial := by
        rw [e5, Nat.factorial_succ]; push_cast; ring
      rw [f1, f2] at h
      have hp : ((r:ℚ) + b + 2) ≠ 0 := by positivity
      simp only [bowl]
      generalize ((r + 1 + b + 1 + (l.count true + l.count false)).factorial : ℚ) = F at h ⊢
      have e : ((r:ℚ) + 1) / (r + b + 2) * bowl (r+1) b l * ((r.factorial : ℚ) * b.factorial * F)
          = (bowl (r+1) b l * ((r + 1) * r.factorial * b.factorial * F)) / (r + b + 2) := by ring
      rw [e, div_eq_iff hp]
      linear_combination h
    | false =>
      have h := ih r (b+1)
      have e1 : (false :: l).count true = l.count true := by simp
      have e2 : (false :: l).count false = l.count false + 1 := by simp
      have e3 : r + b + 1 + (l.count true + (l.count false + 1))
          = r + (b + 1) + 1 + (l.count true + l.count false) := by ring
      have e4 : b + (l.count false + 1) = b + 1 + l.count false := by ring
      have e5 : r + (b + 1) + 1 = (r + b + 1) + 1 := by ring
      rw [e1, e2, e3, e4]
      have f1 : ((b+1).factorial : ℚ) = (b+1) * b.factorial := by
        rw [Nat.factorial_succ]; push_cast; ring
      have f2 : ((r + (b + 1) + 1).factorial : ℚ) = (r + b + 2) * (r + b + 1).factorial := by
        rw [e5, Nat.factorial_succ]; push_cast; ring
      rw [f1, f2] at h
      have hp : ((r:ℚ) + b + 2) ≠ 0 := by positivity
      simp only [bowl]
      generalize ((r + (b + 1) + 1 + (l.count true + l.count false)).factorial : ℚ) = F at h ⊢
      have e : ((b:ℚ) + 1) / (r + b + 2) * bowl r (b+1) l * ((r.factorial : ℚ) * b.factorial * F)
          = (bowl r (b+1) l * (r.factorial * ((b + 1) * b.factorial) * F)) / (r + b + 2) := by ring
      rw [e, div_eq_iff hp]
      linear_combination h

/-- 70.76 No repetition is worth more than (P-a)GL/(G+L). -/
theorem repetition (θ P a G L : ℝ) (hG : 0 < G) (hL : 0 < L) (ha : 0 ≤ a) (ha1 : a ≤ 1)
    (hP : 0 ≤ P) (hP1 : P ≤ 1) :
    min ((1 - θ) * (1 - a) * L - θ * (1 - P) * G) (θ * P * G - (1 - θ) * a * L)
      ≤ (P - a) * (G * L) / (G + L) := by
  rw [le_div_iff₀ (by linarith)]
  set X := (1 - θ) * (1 - a) * L - θ * (1 - P) * G with hX
  set Y := θ * P * G - (1 - θ) * a * L with hY
  have h1 : 0 ≤ P * G + a * L := by positivity
  have h2 : 0 ≤ (1 - P) * G + (1 - a) * L := by
    have := mul_nonneg (sub_nonneg.mpr hP1) hG.le
    have := mul_nonneg (sub_nonneg.mpr ha1) hL.le
    linarith
  have h3 : (P * G + a * L) * X + ((1 - P) * G + (1 - a) * L) * Y = (P - a) * (G * L) := by
    rw [hX, hY]; ring
  have h4 := mul_le_mul_of_nonneg_left (min_le_left X Y) h1
  have h5 := mul_le_mul_of_nonneg_left (min_le_right X Y) h2
  nlinarith

/-- 75.3(ii) Payments that add up to zero cannot lift the worst off above the mean. -/
theorem worst_off {n : ℕ} (hn : 0 < n) (x t : Fin n → ℝ) (ht : ∑ i, t i = 0) :
    ∃ i, x i + t i ≤ (∑ j, x j) / n := by
  by_contra h
  push_neg at h
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have h1 : ∑ _i : Fin n, (∑ j, x j) / (n:ℝ) < ∑ i, (x i + t i) :=
    Finset.sum_lt_sum_of_nonempty ⟨⟨0, hn⟩, mem_univ _⟩ (fun i _ => h i)
  rw [Finset.sum_add_distrib, ht, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul, mul_div_cancel₀ _ hn'.ne'] at h1
  linarith

/-- 74.2(iii) Three rules that can be kept two at a time and not together. -/
theorem pairs_not_enough : let r1 := fun a b : Bool => a || b
    let r2 := fun a b : Bool => a || !b
    let r3 := fun a _b : Bool => !a
    (∃ a b, r1 a b ∧ r2 a b) ∧ (∃ a b, r1 a b ∧ r3 a b) ∧ (∃ a b, r2 a b ∧ r3 a b) ∧
      ¬ ∃ a b, r1 a b ∧ r2 a b ∧ r3 a b := by decide

end NWO

#print axioms NWO.arrow
#print axioms NWO.sen
#print axioms NWO.bowl_formula
#print axioms NWO.repetition
#print axioms NWO.worst_off
#print axioms NWO.pairs_not_enough
