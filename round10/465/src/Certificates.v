(* Cumulative selected arithmetic and induction lemmas. *)
Require Import Reals Lra Psatz Ring.
Open Scope R_scope.

Lemma adc_error (x y m : R) :
  - (1/128) <= x-y -> x-y <= 1/128 ->
  - (1/32) <= y-m -> y-m <= 1/32 ->
  - (5/128) <= x-m /\ x-m <= 5/128.
Proof. intros; split; lra. Qed.
Lemma adc_low (x y t : R) : y-x <= 1/128 -> x < t-1/128 -> y<t.
Proof. intros; lra. Qed.
Lemma adc_high (x y t : R) : x-y <= 1/128 -> t+1/128<x -> t<y.
Proof. intros; lra. Qed.
Lemma amp_rate (g c : R) : 9/10 <= g -> c <= 6/5 -> (3/4)*c <= g.
Proof. intros; lra. Qed.
Lemma osc_gap (l h : R) : 7/25<=l -> l<=8/25 -> 17/25<=h -> h<=18/25 ->
  9/25<=h-l /\ h-l<=11/25.
Proof. intros; split; lra. Qed.
Lemma buck_boundary (r : R) : 1/10<=r -> -(7/5)*r^2+(2/25)*r<=0.
Proof.
  intros Hr. assert (H0: 0<=r) by lra.
  assert (H1: 0<= (r-1/10)*r).
  { apply Rmult_le_pos; lra. }
  nra.
Qed.
Lemma buck_P_lower (x y : R) : x^2+y^2<=3*x^2-2*x*y+2*y^2.
Proof. pose proof (Rle_0_sqr (x-y)); pose proof (Rle_0_sqr x); unfold Rsqr in *; nra. Qed.
Lemma buck_P_upper (x y : R) : 3*x^2-2*x*y+2*y^2<=4*(x^2+y^2).
Proof. pose proof (Rle_0_sqr (x+y)); pose proof (Rle_0_sqr y); unfold Rsqr in *; nra. Qed.
Section PrefixClosure.
Variable S : Type.
Variables init safe : S -> Prop.
Variable step : S -> S -> Prop.
Inductive reach : S -> Prop :=
| reach_init : forall x, init x -> reach x
| reach_step : forall x y, reach x -> step x y -> reach y.
Lemma prefix_safe : (forall x, init x -> safe x) ->
 (forall x y, safe x -> step x y -> safe y) ->
 forall x, reach x -> safe x.
Proof. intros Hi Hs x H. induction H as [x Hx|x y Hx IH Hxy].
- exact (Hi x Hx).
- exact (Hs x y IH Hxy).
Qed.
End PrefixClosure.
Lemma pwm_inward (r : R) : 1/10 <= r -> -(7/5)*r^2+(2121/20000)*r < 0.
Proof. intros Hr. assert (H0: 0<r) by lra.
 assert (H1: 0< (7/5)*r-2121/20000) by lra.
 pose proof (Rmult_lt_0_compat r ((7/5)*r-2121/20000) H0 H1). nra. Qed.
Lemma adc_resolution_budget : (17/2048)/(5/2048) < 4.
Proof. lra. Qed.
Lemma ring_inward (x y u : R) : x<=1/100 -> y<=1/100 -> u<=1/100 ->
 -2/100+(x+y)/4+u<0.
Proof. intros; lra. Qed.
Lemma pwm_r3_margin (r : R) : 1/10 <= r ->
  -(7/5)*r^2+(689241/5000000)*r < 0.
Proof.
  intros Hr. assert (H0: 0<r) by lra.
  assert (H1: 0<(7/5)*r-689241/5000000) by lra.
  pose proof (Rmult_lt_0_compat r ((7/5)*r-689241/5000000) H0 H1).
  nra.
Qed.
Lemma dac_r3_adjacent (d e1 e2 : R) : 85/1600<=d -> e1<=1/800 -> -1/800<=e2 ->
  81/1600<=d+e2-e1.
Proof. intros; lra. Qed.
Lemma event_r3_error (e : R) : e<=1/200 -> (3/4)*e+1/1000<1/200.
Proof. intros; lra. Qed.
Lemma leaf_r3_test (x y : R) : 0<x^2-2*x*y+y^2+1/10.
Proof. pose proof (Rle_0_sqr (x-y)); unfold Rsqr in *; nra. Qed.
Lemma r4_fold_tangent (z dx dz : R) : z = 0 -> dx = 2*z*dz -> dx = 0.
Proof. intros Hz H; subst z; nra. Qed.
Lemma r4_charge_mass (c a v : R) : 4/5<=c<=6/5 -> -1/20<=a<=1/20 ->
  7/10<=v<=11/10 -> 189/250<=c*(1+a*v)<=633/500.
Proof.
  intros [Hc1 Hc2] [Ha1 Ha2] [Hv1 Hv2].
  assert (H1 : 0 <= (a+1/20)*v) by (apply Rmult_le_pos; lra).
  assert (H2 : 0 <= (1/20-a)*v) by (apply Rmult_le_pos; lra).
  assert (H3 : -11/200 <= a*v <= 11/200) by nra.
  assert (H4 : 0 <= c*(1+a*v-189/200)) by (apply Rmult_le_pos; lra).
  assert (H5 : 0 <= c*(211/200-(1+a*v))) by (apply Rmult_le_pos; lra).
  split; nra.
Qed.
Lemma r5_charge_balance (c d u v w : R) :
  (c+d)*w = c*u+d*v -> c*(w-u)+d*(w-v)=0.
Proof. intros H; replace (c*(w-u)+d*(w-v)) with ((c+d)*w-(c*u+d*v)) by ring; lra. Qed.
Lemma r5_charge_mass_perturb (m e : R) :
  189/250<=m<=633/500 -> -1/100<=e<=1/100 -> 373/500<=m+e<=319/250.
Proof. intros; lra. Qed.
Lemma r5_reset_sequence (r : nat -> R) (a b E : R) :
  0<=a -> r O<=E -> a*E+b<=E ->
  (forall n, r (S n)<=a*r n+b) -> forall n, r n<=E.
Proof.
  intros Ha H0 Hb Hs n. induction n as [|n IH].
  - exact H0.
  - assert (Hm: a*r n <= a*E).
    { apply Rmult_le_compat_l; [exact Ha | exact IH]. }
    specialize (Hs n). lra.
Qed.
Lemma r6_quartic_bregman (u v : R) :
 v^4-u^4-4*u^3*(v-u) = (v-u)^2*(v^2+2*v*u+3*u^2).
Proof. ring. Qed.
Lemma r6_reset_energy (u v p q w z b lam : R) :
 q=p-lam -> v=b -> (v*q-z)-(u*p-w) = -b*lam-(z-w-p*(v-u)).
Proof. intros Hq Hv; rewrite Hq, <- Hv; ring. Qed.
Lemma r6_cubic_gap (u v : R) : 0<=u -> 0<=v -> v<=u -> (u-v)^3<=u^3-v^3.
Proof. intros Hu Hv H. assert (H0: 0<=3*u*v*(u-v)) by (repeat apply Rmult_le_pos; lra). nra. Qed.
