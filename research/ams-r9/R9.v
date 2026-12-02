Require Import Reals Lra Psatz Ring.
Open Scope R_scope.
Lemma fold_factor (r z : R) : 3*r*r=1 ->
  (z^3-z)-(r^3-r)=(z-r)^2*(z+2*r).
Proof. intros H. replace ((z^3-z)-(r^3-r)) with ((z-r)^2*(z+2*r)+(3*r*r-1)*(z-r)) by ring. replace (3*r*r-1) with 0 by lra. ring. Qed.
Lemma outer_slope (z:R): 3/4<=z<=5/4 -> 11/16<=3*z^2-1<=59/16.
Proof. intros [H1 H2]. assert (H3:0<=(z-3/4)*(z+3/4)) by (apply Rmult_le_pos; lra). assert (H4:0<=(5/4-z)*(5/4+z)) by (apply Rmult_le_pos; lra). split; nra. Qed.
Lemma ladder_coercivity (x y:R): (3/8)*(x^2+y^2)<=x^2+(x-y)^2.
Proof. pose proof (Rle_0_sqr (13*x-8*y)); pose proof (Rle_0_sqr y); unfold Rsqr in *; nra. Qed.
Lemma auxiliary_conservation (z p h s k q:R): h=p-(z^3-z) -> q=p+k*s -> z^3-z+k*s+h=q.
Proof. intros H1 H2; rewrite H1,H2; ring. Qed.
Lemma reset_distinct : exists x y:R, x<>y /\ x^3-x=0 /\ y^3-y=0.
Proof. exists (-1),1. repeat split; nra. Qed.
