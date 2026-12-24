Require Import Reals Lra Psatz Ring.
Open Scope R_scope.
Lemma hold_range (p w c:R): -7/32<=p<=7/32 -> -1/32<=w<=1/32 ->
 -5/128<=c<=5/128 -> -37/128<=p+w-c<=37/128.
Proof. intros; split; lra. Qed.
Lemma set_margin (w c:R): -1/32<=w<=1/32 -> -5/128<=c<=5/128 ->
 55/128<=1/2+w-c.
Proof. intros; lra. Qed.
Lemma outer_secant (x y:R): 3/4<=x -> 3/4<=y -> 11/16<=x^2+x*y+y^2-1.
Proof. intros. assert(Hx:0<=(x-3/4)*(x+3/4)) by (apply Rmult_le_pos; lra).
 assert(Hy:0<=(y-3/4)*(y+3/4)) by (apply Rmult_le_pos; lra).
 assert(Hxy:0<=(x-3/4)*y) by (apply Rmult_le_pos; lra). nra. Qed.
Lemma cubic_difference (x y:R): (x^3-x)-(y^3-y)=(x-y)*(x^2+x*y+y^2-1).
Proof. ring. Qed.
