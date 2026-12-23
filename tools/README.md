# Certified lower bound for the Chapter-1 quasipotential

`qp_lp.py` maximises a piecewise-linear subsolution of the Hamilton-Jacobi
inequality `H(z, grad U) <= 0` for the homochirality jump model of Chapter 1
(rates j = v = 1/2000, d = 1/10, u = 551/500, b = 1, c = 9, r = 1/1000), which
gives `W >= min(U on the diagonal, U on the far boundary) - U(branch)`.

`qp_verify.py` re-checks the same U in exact rational arithmetic and prints the
certified bound; it writes `qp_certificate.json`.

The published enclosure is `0.10649345 < W < 0.42161199`; a numerical
(non-certified) minimisation of the geometric action puts the true value near
0.4175, so the whole published gap sits on the lower side.  The certified bound
improves as the mesh density `--dens` grows: the piecewise-linear certificate
loses O(cell size) per cell because the true quasipotential satisfies
`H(z, grad V) = 0` with equality along the optimal corridor.

Run locally:

    python tools/qp_lp.py --dens 2 --hours 5 --out qp_d2
    python tools/qp_verify.py qp_d2_U.npy qp_d2_mesh.npy
