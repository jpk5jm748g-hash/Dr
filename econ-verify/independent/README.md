# Independent proofs of the remaining 33 statements (Chapter 58)

Run `bash run_all.sh`. The output of the last run is in `results/`.

| File | Statements of the index |
|---|---|
| `iv.h`, `eco.h`, `cov.h` | intervals and derivatives, the funded economy, the search |
| `test_tools.cpp`, `compare_model.py` | tests of the tools against quadruple precision, differences and the original equations |
| `yearly_actions.cpp` | 219, 221 (costs) |
| `optima.cpp` | 229, 247, 248, 255, 263 and the base optimum |
| `minimum_dose.cpp` | 252, 257, 258, 260, 262, 264, R37.1 (lower bounds, critical values) |
| `feasibility.cpp` | 221, 228, 241, 246, 248, 251, 252, 257, 262, 264, R37.1 (all shocks, all later years) |
| `contraction.cpp` | 231, 241 |
| `exact_checks.py` | 26, 93, 172, 173, 206 to 210, 213, 249, 250, 252, 253, 254, 260 |
| `harmonic_forecast.py` | the archived out-of-sample test, without statsmodels |

`standins/` holds small exact replacements for the parts of SymPy and mpmath that some archived programs import. With this folder on `PYTHONPATH` those programs run without the packages.
The sector coefficients are constructed. The GDP series is the archived IMF/FRED series.
