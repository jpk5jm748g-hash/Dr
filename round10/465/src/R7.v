Require Import Reals Lra Psatz Ring.
Open Scope R_scope.
Lemma cubic_fold_expansion (z w : R) : 3*z*z=1 ->
 (z+w)^3-(z+w)-(z^3-z)=3*z*w^2+w^3.
Proof. intros H. replace ((z+w)^3-(z+w)-(z^3-z)) with ((3*z*z-1)*w+3*z*w^2+w^3) by ring. replace (3*z*z-1) with 0 by lra. ring. Qed.
Lemma cubic_fold_tangent (z dz dp : R) : 3*z*z=1 -> dp=(3*z*z-1)*dz -> dp=0.
Proof. intros H J. replace (3*z*z-1) with 0 in J by lra. nra. Qed.
Lemma cubic_middle_orientation (z e : R) : -1/3<=z<=1/3 -> -1/8<=e<=1/8 ->
 3*z^2-1+e<= -13/24.
Proof. intros [H1 H2] [H3 H4]. assert (H5:0<=(z+1/3)*(1/3-z)) by (apply Rmult_le_pos; lra). nra. Qed.
Lemma cubic_outer_orientation (z e : R) : 3/4<=z -> -1/8<=e ->
 9/16<=3*z^2-1+e.
Proof. intros H1 H2. assert (H3:0<=(z-3/4)*(z+3/4)) by (apply Rmult_le_pos; lra). nra. Qed.
Lemma taylor_residual_identity (x : R) :
 (1-x+x^2/2-x^3/6+x^4/24)+(-1+x-x^2/2+x^3/6)=x^4/24.
Proof. ring. Qed.
Lemma residual_step_bound (r : nat -> R) (a b E : R) :
 0<=a -> r O<=E -> a*E+b<=E -> (forall n, r (S n)<=a*r n+b) -> forall n, r n<=E.
Proof. intros Ha H0 Hb Hs n. induction n as [|n IH]. exact H0.
 assert (Hm: a*r n<=a*E) by (apply Rmult_le_compat_l; assumption). specialize (Hs n); lra. Qed.
