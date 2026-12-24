Written before the data were opened (UCDP Peace Agreement Dataset 22.2).
Outcome: the agreement ended (variable `ended`=1) within five years of signature (`duration` minus `pa_date`). Agreements signed after 2016 are left out.
From Theorem w:pr (price of a lasting peace) and w:in (incidents), failure should be RARER if
 1 inclusive=1 : all parties are in the agreement (nobody left out of the list D)
 2 pko=1       : a peacekeeping operation is provided for (guarantee: lower A, higher D)
 3 shagov=1 or shaloc=1 or regdev=1 : peace is worth more to those who could fight (higher P)
 4 co_impl=1   : a commission deals with incidents
Test: share failed with and without; logistic regression on all four with controls (type, decade); p values by shuffling between whole conflicts and by a bootstrap over conflicts.

Correction after the first run (predictions unchanged): in the file `ended` is 1 (134), 0 (2) or blank (238). The first run dropped the blanks and so kept almost only failed agreements. A blank with no end date is now read as "has not ended". Agreements that ended at an unknown date are left out.
