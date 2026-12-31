# Machine-checked steps from the Mathematics R3 supplement

Nine steps from the supplement *Further Results* are restated here and proved in
Lean 4 against Mathlib.  The library contains no `sorry`, so a successful
`lake build` is a complete check of every statement in it.

| file | study | what is checked |
|---|---|---|
| `Study10Trig.lean` | 10 | the four-term boundary expression collapses to `sin(ω/2)/(2ω) − 2cos(ω/2)/ω²`, and the two spectral branches are disjoint |
| `Study13Average.lean` | 13, 36 | some term of a finite sum is at least the average |
| `Study20Descent.lean` | 20 | the descent sequence bounds the rank, determines it against a matching lower bound, forces the p-part of Sha to vanish, and Cassels' square theorem gives the numerical gap |
| `Study21Parity.lean` | 21 | for odd `r`, evenness of `r·v` forces evenness of `v`; the step fails at `r = 4` |
| `Study23Jacobian.lean` | 23 | the Jacobian of two functions of a common form vanishes identically |
| `Study28Handles.lean` | 28 | the Euler relation `h₁ − h₂ + h₃ = 0` and the collapse of every configuration with `h₁ + h₃ ≤ 1` |
| `Study38Gap.lean` | 38 | the counting gap at one thousand variables exceeds `2^978` |
| `Study49Moment.lean` | 49 | the second moment of `L` layers about the midsurface is `L(L²−1)/12` |
| `Study06Margins.lean` | 6 | both duodecimal margins exceed one, so every weighting of them does |

## Running the check

```
lake exe cache get
lake build
```

The workflow `.github/workflows/lean-math-r3.yml` does the same on a runner and
keeps the full log as an artifact.
