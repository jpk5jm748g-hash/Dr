Require Import Reals Lra Psatz Ring.
Open Scope R_scope.
Lemma reciprocal_difference (x y:R):
 (x^3-x-2*y)-(y^3-y-2*x)=(x-y)*(x^2+x*y+y^2+1).
Proof. ring. Qed.
Lemma reciprocal_factor_positive (x y:R): 0<x^2+x*y+y^2+1.
Proof. pose proof (Rle_0_sqr (x+y/2)); pose proof (Rle_0_sqr y); unfold Rsqr in *; nra. Qed.
Lemma radial_energy_lower (x y:R): (x^2+y^2)^2/2<=x^4+y^4.
Proof. pose proof (Rle_0_sqr (x^2-y^2)); unfold Rsqr in *; nra. Qed.
Lemma radial_energy_upper (x y:R): x^4+y^4<=(x^2+y^2)^2.
Proof. pose proof (Rle_0_sqr (x*y)); unfold Rsqr in *; nra. Qed.
Lemma angular_bound (x y:R): -((x^2+y^2)^2)<=4*x*y*(x^2-y^2)<= (x^2+y^2)^2.
Proof. pose proof (Rle_0_sqr (2*x*y+(x^2-y^2))); pose proof (Rle_0_sqr (2*x*y-(x^2-y^2))); unfold Rsqr in *; split; nra. Qed.
Lemma residual_margin : 4/1000+(1/5000)*(18004/1000)/(7998/10000)<1/100.
Proof. lra. Qed.
Lemma rail_bias_margin : 8/1000*(17/10)>1/100.
Proof. lra. Qed.
