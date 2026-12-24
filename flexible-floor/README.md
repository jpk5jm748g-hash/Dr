# Layout R with flexible floors
Exact rational certificate for Theorem C.35 of *Architecture and Civil Engineering*.
27 free nodes (no rigid floor), 48 bars, 24 floor beam lines, all 1177 states with at most two lost bars.
`certify.py VA VB` decides every inequality in rational arithmetic. `check.py` is an independent floating point test. `scan.py` was used only to choose the beam data.

`../flexible-base` adds bar joints and foundations (Theorem C.36).
