# Test of the gap A - P - D on 20 agreements
Written before the draw (30 December 2026).

Frame: the 345 agreements of `results/wars_used.csv` (UCDP Peace Agreement Dataset 22.2, signed 1975-2016, outcome after five years known).
Draw: rank by SHA-256 of the seed in `draw.py`, a bar and the id of the agreement; go down the list, at most one agreement per conflict, until there are 20. Anybody can recompute it.
Coding: two people who do not work together and who have not seen the outcome or `wars_used.csv`. For each case they use only sources dated before the signature. For the party with the most reason to fight again they write, per fighter and year in dollars of the time, the low, middle and high value of
 A what a year of war brings, P what a year of peace brings under the agreement, D what a breach costs (deposit, guarantee, lost aid), and the source of each number.
The coded gap is (A-P-D)/(A+P+D) at the middle values. Coders also mark how sure they are that they do not know the outcome; a case that a coder recognizes is replaced by the next on the list for both.
Agreement between coders: rank correlation of the two gaps. Below 0.6 the method is corrected first and no test is made.
Prediction: agreements that broke within five years had the larger mean gap. Test: one-sided rank test at 5 percent, once.
Result either way is published. Twenty cases are a trial of the method; see the power table printed by `draw.py`.
