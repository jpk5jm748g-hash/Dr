# Part 11, item 338 (FGNRA R11): whole-core RTL regression and synthesis

Manuscript item (book p. 14664): "Whole-core automated sequential ... synthesis ... remain open";
p. 14674: the pilot wrapper and tree RTL "are written but not yet executed".

This job is the author's own R11 verification workflow (`upstream_fgnra-r11-private.yml`, branch
`research/fgnra-r11-20261213` of the Dr repository), unchanged in its tool steps, with three edits:
it checks out that branch explicitly, its timeout is 10 minutes, and its artifact has a new name.

Steps (one job, about 5-8 minutes on ubuntu-24.04 with a debian:trixie container):
1. hash-gated restore of `fgnra_r7.sv`, `fgnra_r7_tb.sv` and the R9-R11 sources; regenerate
   `fgnra_r8.sv`, `fgnra_r10.sv`, `fgnra_r11.sv` and compare SHA-256 with the pinned values;
2. Icarus Verilog whole-core regression (`R11 SERIAL CORE PASS` required);
3. Yosys generic synthesis of the entire hierarchical core with `check -assert`, storage/tree audit;
4. SKY130 HD TT mapping (pinned, hash-checked liberty), audit of the mapped netlist;
5. OpenSTA nominal prelayout timing at 100 ns.

Run (round2-certs): workflow `.github/workflows/p338.yml` (push on part11/338/** or dispatch). The Dr repository is
public, so the job uses standard GitHub-hosted minutes only (no paid/private minutes, no private repository); the
dispatch gate of the private upstream workflow is removed. The job ends with `verify.py evidence` and uploads
artifact `part11-338-r11-evidence`. Timeout 20 min (vvp cap 14 min).

What a PASS establishes: whole-core RTL regression on the testbench vectors, synthesizability and the
mapped-netlist audit, and nominal TT timing. It does not establish sequential equivalence between RTL
and mapped netlist (a further `equiv_*`/SBY step), PVT corners, layout, or energy.
