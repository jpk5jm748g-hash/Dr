# Test of the gap on 20 agreements
The rules (1) to (4) were fixed in Chapter 69 of the book (section on the gap in five wars) before the draw and are not changed.
(1) From the 345 agreements of `results/wars_used.csv` (UCDP Peace Agreement Dataset 22.2), without the five agreements already used, 20 are drawn by a published lot.
(2) Two people who are not told the outcome write down for each, from sources older than the agreement, what a year of war brings a fighter after costs and what a year of peace is offered to bring, and publish both numbers.
(3) The agreements are ordered by the difference, and only then are the outcomes opened.
(4) Statistic: the number of pairs, one broken and one kept, in which the broken one has the larger difference. The theory passes if so high a number would come from a random order with probability below five percent.

Details of the lot, set before it was run: rank by SHA-256 of the seed in `draw.py`, a bar and the UCDP id; go down the list, at most one agreement per conflict. None of the five agreements already used came up.

Correction of 30 December 2026, before anybody has coded: the first version of this file named another formula, (A-P-D)/(A+P+D), and a rule for replacing cases. Both are withdrawn, because the book had already fixed (2) and (4). The draw did not depend on them.

Practical points that change none of the rules: coders do not work together, do not open `wars_used.csv` or the UCDP file, note every source with its date, and note whether they believe that they know how the agreement ended. If a number cannot be found, they write "not found"; a case without numbers from either coder cannot be ordered and is listed as such. The results are given for each coder and for the mean of both.
The next 40 agreements on the list (`draw60.csv`) are kept for a second, separate test.

Forms: `coder_A.csv` and `coder_B.csv`. Program: `score.py`. It was written before anybody had coded and was tried with invented numbers only. Where both coders give a number for a case their mean is used, where only one does, his. The result for the mean decides; those of the single coders are given beside it.
