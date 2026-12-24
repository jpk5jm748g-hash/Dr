# round10/132 — Twisted clock R21 full-delay model: occupancy, slips, winding diffusion (numerical)

Model: R21 white-torque nonlinear stochastic retarded sine PLL (book p.10350 Eq.(1) with the R21 receiver
line noise), parameters copied from the R31 cumulative release modules R19/R20/R21 (G, tau=150 ps, delay 8 ps,
receiver 5 ps, q_twist=47563.49 s^-1, q_ring=380507.89 s^-1, calibration harmonics, 300 K OU resistor noise),
integrated with the same Euler-Maruyama step order as R21/src/simulate_r21.py at dt=1 ps.
Torque-noise intensity scaled by s (q -> s q) to reach the slip regime; s=1 is the physical model.
Outputs per shard: time in each stable lock (max edge-phase distance < 0.5 rad), outside time, lock-to-lock
transitions, lifted-phase increment variances at lags 10 ns..160 us. Local probes (12-20 s): s=1, 200, 400
no transitions; s=700 one transition in 42 us; s=2000 843 transitions in 59 us.
Matrix 8 s x 2 (twist/ring) x 4 seeds = 64 jobs, 12-min wall budget each (timeout-minutes 20).
These are numerical estimates with Poisson intervals and an Arrhenius extrapolation, not certified bounds.
