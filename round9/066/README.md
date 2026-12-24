# 066 round 9 — IEEE P802.3dj public channel data (measured-channel input)

The manuscript (book p. 12241) names the public IEEE P802.3dj channel data as the next measured-channel input.
The local session cannot reach ieee802.org; the GitHub runner fetches the public archive
`heck_3dj_02_2403.zip` and checks the SHA-256 pinned in the author's own archived code
(`v5_ieee_diagnostics.py`, 85208524...9e16). The archive itself is not committed.

Per S4P file: frequency grid, sampled max singular value of S (passivity on the sample grid only),
reciprocity defect, mixed-mode SDD21 (port convention 12|34 or 13|24 chosen by the DC limit), and
insertion loss at 26.5625, 53.125 and 56 GHz (linear interpolation in dB between samples).

Scope: a sampled singular value <= 1 is a necessary condition for passivity, not a continuous-frequency
certificate; inter-sample passivity needs a fitted passive model (book Lemmas on positive-real
interpolation). Insertion loss is compared with the 40-50 dB benchmark statement on p. 12241.

Run: one job (seconds of compute), 14-min internal deadline with JSON saved after every file; verify job
recomputes every max singular value with numpy.linalg.norm(.,2) from the same archive and checks all
per-file SHA-256. Local tiny test: `python3 -I mktest.py t.zip` then `s4p066.py --archive t.zip --sha <sha>`.
