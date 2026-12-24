/* Pulsed liquid jet entering gas at rest, axisymmetric two-phase Navier-Stokes (Basilisk).
   Units: bore D, exit speed U, liquid density. usage: ./jet Re We level tend */
#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "tag.h"
#include <sys/time.h>
#define FR (0.697019/pi)
#define AMP 0.02
double Re = 200., We = 10.5, tend = 60.; int maxl = 10; double wall0, wlim = 1500.;
u.n[left] = dirichlet (y < 0.5 ? 1. + AMP*sin(2.*pi*FR*t) : 0.);
u.t[left] = dirichlet (0.);
p[left] = neumann (0.);
pf[left] = neumann (0.);
f[left] = (y < 0.5);
u.n[right] = neumann (0.);
p[right] = dirichlet (0.);
pf[right] = dirichlet (0.);
u.n[top] = neumann (0.);
p[top] = dirichlet (0.);
pf[top] = dirichlet (0.);
static double now (void) { struct timeval tv; gettimeofday (&tv, NULL); return tv.tv_sec + 1e-6*tv.tv_usec; }
int main (int argc, char ** argv) {
  if (argc > 1) Re = atof (argv[1]);
  if (argc > 2) We = atof (argv[2]);
  if (argc > 3) maxl = atoi (argv[3]);
  if (argc > 4) tend = atof (argv[4]);
  if (argc > 5) wlim = atof (argv[5]);
  double Lx = argc > 6 ? atof (argv[6]) : 24.;
  size (Lx); origin (0., 0.); init_grid (64);
  rho1 = 1.; rho2 = 1.204/998.2; mu1 = 1./Re; mu2 = mu1*1.81e-5/1.002e-3; f.sigma = 1./We;
  TOLERANCE = 1e-4; wall0 = now(); run();
}
event init (t = 0) {
  if (!restore (file = "dump")) {
  refine (x < 0.6 && y < 0.8 && level < maxl);
  fraction (f, min (0.5 - y, 0.3 - x));
  foreach() u.x[] = f[];
  }
}
event adapt (i++) { adapt_wavelet ({f, u}, (double[]){0.005, 0.02, 0.02}, maxl, 5); }
event drops (t += 0.1; t <= tend) {
  scalar m[]; foreach() m[] = f[] > 1e-2;
  int n = tag (m);
  double * v = calloc (5*(n + 1), sizeof(double)), * mx = v + n, * ux = mx + n, * x0 = ux + n, * x1 = x0 + n;
  for (int j = 0; j < n; j++) v[j] = mx[j] = ux[j] = 0., x0[j] = HUGE, x1[j] = -HUGE;
  foreach (serial) if (m[] > 0) { int j = m[] - 1; double w = 2.*pi*dv()*f[];
    v[j] += w; mx[j] += w*x; ux[j] += w*u.x[]; if (x < x0[j]) x0[j] = x; if (x > x1[j]) x1[j] = x; }
  for (int j = 0; j < n; j++) printf ("D %g %d %.6g %.5g %.5g %.5g %.5g\n", t, j, v[j], mx[j]/v[j], ux[j]/v[j], x0[j], x1[j]);
  free (v);
  printf ("S %g %d %d %ld %.4g %.0f\n", t, i, n, grid->tn, dt, now() - wall0); fflush (stdout);
}
event iface (t += 5.; t <= tend) { char nm[80]; sprintf (nm, "if-%g.dat", t); FILE * fp = fopen (nm, "w"); output_facets (f, fp); fclose (fp); }
event stop (i++) { if (now() - wall0 > wlim) { char nm[80]; sprintf (nm, "if-last.dat"); FILE * fp = fopen (nm, "w"); output_facets (f, fp); fclose (fp); printf ("STOP %g\n", t); fflush (stdout); dump ("dump"); return 1; } }
