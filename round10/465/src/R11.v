Require Import Reals Lra Psatz Ring Field.
Open Scope R_scope.
Lemma mos_write_margin : (42/25)-(2883/2000)-(19/1000)-(1/100)=419/2000.
Proof. lra. Qed.
Lemma mos_hold_margin : (17/125)-(19/1000)-(1/100)=107/1000.
Proof. lra. Qed.
Lemma write_time_bound : (4080/419)+(2040/107)<30.
Proof. lra. Qed.
Lemma retention_rate : ((3/5)-(6/25)-(3/50))/(6/5)=1/4.
Proof. lra. Qed.
Lemma rc_path_bound (a b c d:R): a<=199196/1000 -> b<=199196/1000 ->
 c<=199196/1000 -> d<=199196/1000 ->
 264*(4*a+3*b+2*c+d+4*103/1000)/1000<527.
Proof. intros; lra. Qed.
Lemma cascade_factor (z:R): z^3-z=z*(z-1)*(z+1).
Proof. ring. Qed.
Lemma path_two (a b r s:R): 0<r -> 0<s ->
 (a+b)^2 <= (r+s)*(a^2/r+b^2/s).
Proof.
 intros Hr Hs.
 apply (Rmult_le_reg_r (r*s)); [apply Rmult_lt_0_compat; assumption|].
 assert (Hr0:r<>0) by lra. assert (Hs0:s<>0) by lra.
 replace ((r+s)*(a^2/r+b^2/s)*(r*s)) with ((r+s)*(s*a^2+r*b^2)) by (field; auto).
 pose proof (Rle_0_sqr (s*a-r*b)); unfold Rsqr in *; nra.
Qed.
