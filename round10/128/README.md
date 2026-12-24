# round10/128 — SQUID gradiometry: continuum-band ASD certificate (0–1 MHz)

Manuscript item (book pp. 8740, 8743): the R31 supplement proves uniform invertibility and
finite PSD on 0–1 MHz but states that a tight continuum-band rank and gradient ASD are not
established. The latest cumulative archive (MOBIUS_SQUID_GRADIOMETRY_R32_A4_CUMULATIVE_20261214)
contains the author's R32 programme that covers the band by 8 segments x 128 cells with a
degree-8 polynomial adjoint certificate. This job re-executes that programme from its inputs
on a clean runner instead of citing the stored outputs.

Inputs (src/, archive layout, SHA-256 checked against the archive manifests R31/R32_SHA256SUMS):
R24 model matrix, R25 carrier, R27 orbit certificate/weights/reference Fourier data and
stability weights, R30 orbit and LO phases, R31 orbit and receiver code, R32 continuum code.
The model constants in certify_receiver.py (l = 2.625e-11 H, Lr = 1 nH, C1 = 60 fF,
C2 = 1/(Lr (2 pi 5 GHz)^2), D1 = 1 mS, T = 4.2 K, Ic = 5 uA) equal those printed on book p. 8740.

Shards: r31 (regenerates the R31 refined orbit certificate, then the four pointwise receiver
enclosures of book Table 1); seg0..seg7 (orbit, then segment j of the R32 polynomial certificate
and its sharp rank/ASD pass). Each shard takes about 1–3 min; internal deadline 14 min.
verify.py merges the artifacts: every one of the 1024 cells must carry an ASD interval and a
positive whitened rank margin, and the cells must cover [0, 2 pi 1e6 / w] in exact rational
arithmetic. ref/ holds the archived values for comparison only (they do not enter the verdict).
Local test: verify.py on the archived outputs gives PASS, envelope [2.7902716, 5.0980324].
