# Static conditions of Theorem 35.19

`static_check.py` computes the static stiffness, the port forces, the field change in the magnet and the two sides of condition (35.33) for the ten-tonne device. It also estimates the shielding inductance in (35.32). `S_book` and `F_book` are the certified values of Chapter 29.

The workflow `levitation-static-check` runs three resolutions side by side. The condition holds if `largest_ratio` is below 1.
