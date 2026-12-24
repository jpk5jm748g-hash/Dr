# 005 — full-device SPICE run of the R25 2692-node network (manuscript p.10766/10772: "full-device SPICE ... remain open")
- rebuild.py: author's exact graph rebuild (SHA-256 asserted), writes r25_full.cir, `--spice` runs ngspice (AC 100 kHz).
- mna.py: independent sparse nodal solution of the same netlist (local run: relative residual 6.0e-14;
  V(n2689)=0.49064888-0.00316314j, V(n2690)=0.00226219+0.00848432j, V(n2691)=0.46797203-0.00006849j, V(n2692)=0.00385609+0.00001720j).
- verify.py: PASS iff ngspice and MNA agree to 1e-6 relative.
One job, < 3 min. Copy workflow.yml to .github/workflows/ in the Dr repository and dispatch.
