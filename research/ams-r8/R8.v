Require Import Reals Lra Psatz Ring.
Open Scope R_scope.
Lemma rail_margin (a:R): a<=65/64 -> (5/4)^3-a*(5/4)-17/32>=39/256.
Proof. intros; lra. Qed.
Lemma hold_margin (a:R): 63/64<=a -> -9/32-((3/4)^3-a*(3/4))>=9/256.
Proof. intros; lra. Qed.
Lemma branch_slope (a z:R): a<=65/64 -> 3/4<=z -> 43/64<=3*z^2-a.
Proof. intros. assert (Hq:0<=(z-3/4)*(z+3/4)) by (apply Rmult_le_pos; lra). nra. Qed.
Lemma projected_reset (d x y:R): x+y=d -> 3*x-y=0 -> x=d/4 /\ y=3*d/4.
Proof. intros; split; lra. Qed.
Lemma skew_monotone (x y:R): x*(2*x+y)+y*(-x+2*y)=2*(x^2+y^2).
Proof. ring. Qed.
Lemma skew_norm (x y:R): (2*x+y)^2+(-x+2*y)^2=5*(x^2+y^2).
Proof. ring. Qed.
Lemma affine_iterate_safe (r:nat->R) (a b E:R): 0<=a -> r O<=E -> a*E+b<=E ->
 (forall n, r (S n)<=a*r n+b) -> forall n,r n<=E.
Proof. intros Ha H0 Hb Hs n; induction n as [|n IH]. exact H0.
 assert (Hm:a*r n<=a*E) by (apply Rmult_le_compat_l; assumption). specialize (Hs n); lra. Qed.
