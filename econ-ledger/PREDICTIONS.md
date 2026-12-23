# Predictions, written before the program was run (24 December 2026)
Paper: One Ledger, Theorem 5 (two forces) and Theorem 1 (ii). Data: Heller and Tubul's public file
(commit 6ec2c5464a067e24f1e113e749f5866dbbe5b33c) of the experiments collected by Dal Bo and Frechette (2018).
Payoffs are scaled: both cooperate 1 each, both defect 0, temptation 1+g, sucker -l.

Known beforehand: the cooperation rate of each treatment (Heller and Tubul, Table 3). So P1 is not a blind test. P2 to P4 are.

Theorem 5 in this game: the power of the other over a player is T = 1+g. What a player gives up in a round is g when he
cooperates with a cooperator and l when he cooperates with a defector. In equilibrium the discounted mean of this is at most delta*T.
Full cooperation therefore needs g <= delta*(1+g).

- P1. Cooperation is lower in treatments with g > delta*(1+g) than in the others. It is a necessary condition only; low cooperation where it holds does not contradict the theorem.
- P2. In every treatment the mean of what is given up is at most delta*T. A treatment whose 95 percent interval lies above the bound refutes the theorem as a description of behavior.
- P3. (People choose what is best for themselves.) Let D be the mean earnings in a match of those who start with cooperation less those who start with defection. Across treatments the share that starts with cooperation rises with D (rank correlation, one-sided permutation test).
- P4. (Who loses what.) By Theorem 1 the lost surplus is the sum of the social costs of the choices. For first-round defections we split it into the part that also hurt the defector (mistake) and the part that only hurt the other. No number is predicted; if mistakes were most of it, incentives would be the wrong place to look.
- Rival. The usual index delta - (g+l)/(1+g+l) (risk dominance) is reported next to ours. We expect it to predict better, because our bound ignores l.

## Correction after the first run
The first run stopped at its own check: the treatment codes of the data file are not the row numbers of the table. Codes were matched again by paper, number of subjects and length of play; for eight treatments of one paper with 20 subjects each, also by the cooperation rate. No prediction was changed and none had been evaluated.
