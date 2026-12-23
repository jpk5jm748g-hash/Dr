# 036 — validated argument principle in |z| ≤ 140.005 with exact delays: NOT RUN (material missing; search recorded)

The exclusion needs the doubled 40-mode main system linearised at the computed soliton state, with the notch delay
exp(−zU) exact. That requires (i) the rational state x0 and model (D = 10^12 rounding, N = 486) stored by the author,
or (ii) everything to recompute it: the fitted fourth-degree dispersion k(f) of the 49 MPB points (only the derived
n_g, D2 values are printed, not the polynomial), the coupler/notch coefficients (r_f, A, θ, T, U, Γ, p, δ_m per mode)
as used in the code. Neither is printed (book pp. 12786–12830, text dump /home/claude/w/p2.txt lines 76424–77300).

Searched (2026-12-24): /home/claude/arch (no a036; 'soliton', 'Kerr', 'Cayley', 'microcomb' only in unrelated
items), /home/claude/push, /home/claude/push2 (G4: "not attempted"), /home/claude/jpk5jm748g-hash/{dr,miracle-solver},
a fresh mirror clone of jpk5jm748g-hash/Dr with all branches (128 commits; only the generic public Kerr FDTD
benchmark workflow `kerr-r11-linear-benchmark.yml`, no state, no matrices). A contour shard program cannot be
written for a characteristic function that is not available; certifying a re-fitted surrogate would certify a
different system. Needed from the author: the R18 `data/` archive (rational x0, linear matrix, source, B).
