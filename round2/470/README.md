# 470 — certified Pierson–Moskowitz results by direct interval integration against |H|²

**Open point (round 1):** a sharp PM certificate (in particular for net power, a non-sign-definite cross term) needs
direct interval integration against |H|². This job does it for the R3/R7 thirteen-state model.

**Model** — rebuilt from the printed declarations (Secs. 2–3, (38)–(43), (58)–(67); R7 nominal = box centre).
Validation before any certification (floating point): ω* = 1.51226360, f* = 56.64389414, C* = 1.4597453e6 exactly as
printed; net power 819.69999 W (R7 Table 12: 819.70), 817.67094 W (R3 §13.4: 817.67), 1940.542 W (Table 4: 1940.54).

**Certified (interval):** the four channel moments m0, m2 (Z, Q = √2 q, Y = η − z, I) of the PM sea, the mean load
power R_L m0_I, the net electric power 0.94 R_L m0_I − 180 W, the Theorem-5 (two-sided Rice) 365-day joint exceedance
bound summed over the four channels (thresholds 1.08 m, 0.45 m, 1.80 m, 80 A), and the PM 1 % 365-day Hs ceiling
(largest Hs whose bound is ≤ 1 %; the bound is increasing in Hs).

**Quadrature.** Main range [0.08, 160] rad/s in ~3.8k panels (PANEL_SCALE shrinks them); per panel the midpoint
value (interval) plus the remainder (b−a)³/24 sup|g''|, with g'' from second-order interval Taylor jets of the complex
transfer functions. Low tail: ∫₀^w S = (Hs²/16) exp(−1.25 (ωp/w)⁴) exactly, times sup|H|² on dyadic panels down to
1e-300. High tail: S ≤ c ω⁻⁵ with sup|H|² from dyadic panels to 2²⁰ × 160 and an explicit decay bound beyond.

**Rigour label: interval** (binary64, one-ulp outward + − × / √; exp widened 4 ulp; erfc upper bound evaluated at the
lower end with a 1e-14 relative allowance — libm assumptions as in round 1).

**Local smoke test (full run, 16 shards, 9 s):** R7 nominal (R_L = 7.456758, Hs = 0.8230977946): net power
∈ [819.6911, 819.7089] W, 365-day joint bound ≤ 0.370 %. R3 reference (R_L = 7.516677, Hs = 0.8230978): net
∈ [817.6621, 817.6798] W (printed 817.67), bound ≤ 0.3203 % (printed numerical 0.3196 % on the finite grid);
Hs = 1.2: net ∈ [1940.5235, 1940.5611] W (Table 4: 1940.54). PM 1 % ceiling (R_L = 7.516677): Hs ≤ 0.844366 m.
The Actions run uses PANEL_SCALE = 0.25 for narrower enclosures.
