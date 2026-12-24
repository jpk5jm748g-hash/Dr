#include "grid/quadtree.h"
#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "tension.h"
#include <stdlib.h>
#include "tag.h"
int lev=7, adaptive=0, repair=0;
double v0, prev, regrid=0., between=0., maxregrid=0., maxbetween=0., maxdef=0.;
double volume() {
  double v=0.;
  foreach(reduction(+:v)) v+=f[]*dv();
  return 2.*pi*v;
}
// This conservative remap preserves the discrete radial-volume
// moment, not necessarily the reconstructed interface normal.
static void radial_refine(Point point, scalar s) {
  double target=4.*y*s[], sum=0., capacity=0.;
  fraction_refine(point,s);
  foreach_child() sum+=y*s[];
  double defect=target-sum;
  if(defect>=0.) {
    foreach_child() capacity+=y*(1.-s[]);
    if(capacity>0.) {
      double a=clamp(defect/capacity,0.,1.);
      foreach_child() s[]+=a*(1.-s[]);
    }
  } else {
    foreach_child() capacity+=y*s[];
    if(capacity>0.) {
      double a=clamp(-defect/capacity,0.,1.);
      foreach_child() s[]*=1.-a;
    }
  }
}
static void radial_restrict(Point point,scalar s) {
  double sum=0.;
  foreach_child() sum+=y*s[];
  s[]=sum/(4.*y);
}
int main(int argc,char **argv) {
  lev=atoi(argv[1]); adaptive=atoi(argv[2]); repair=atoi(argv[3]);
  size(atof(argv[5])); origin(0.,0.); periodic(right);
  init_grid(adaptive?32:(1<<lev));
  rho1=1.; rho2=.1; mu1=.001; mu2=.001; f.sigma=1.;
  TOLERANCE=atof(argv[4]);
  run();
}
event init(t=0) {
  if (adaptive)
    refine(fabs(y-.05*(1.+.2*cos(4.*pi*x))) < 2.*Delta && level<lev);
  fraction(f,.05*(1.+.2*cos(4.*pi*x))-y);
  if(repair) {
    set_restriction(f,radial_restrict);
    f.refine=radial_refine;
    set_prolongation(f,radial_refine);
  }
  v0=prev=volume();
}
event adapt(i++) {
  double b=volume();
  double transport=b-prev;
  between+=transport; maxbetween=max(maxbetween,fabs(transport));
  if(adaptive) adapt_wavelet((scalar *){f,u},(double[]){.005,.03,.03},lev,5);
  double a=volume(), d=a-b;
  regrid+=d; maxregrid=max(maxregrid,fabs(d));
  prev=a; maxdef=max(maxdef,fabs(a-v0)/v0);
}
event report(t=0;t<=.075;t+=.005) {
  double v=volume(), lo=0., hi=0.;
  foreach(reduction(+:lo) reduction(+:hi)) {
    if(fabs(x-.25)<.015) lo+=2.*pi*f[]*dv();
    if(fabs(x-.125)<.015) hi+=2.*pi*f[]*dv();
  }
  fprintf(stdout,"METRIC lev=%d amr=%d repair=%d t=%.8g v0=%.15g v=%.15g rel=%.9g regrid=%.15g between=%.15g pending=%.15g maxregrid=%.9g maxbetween=%.9g maxdef=%.9g ledger=%.9g neck=%.12g lobe=%.12g\n",lev,adaptive,repair,t,v0,v,fabs(v-v0)/v0,regrid,between,v-prev,maxregrid/v0,maxbetween/v0,maxdef,fabs(v-v0-regrid-between-(v-prev))/v0,lo,hi);
  fprintf(stdout,"FLUX lev=%d tol=%.3g L=%.3g t=%.8g pred=%.17g actual=%.17g maxstepres=%.17g other=%.17g\n",lev,TOLERANCE,L0,t,2.*pi*diag_pred/v0,2.*pi*diag_actual/v0,2.*pi*diag_max_res/v0,(between+v-prev-2.*pi*diag_actual)/v0);
  for(int k=0;k<3;k++) {
    double th=(double[]){1e-8,.01,.5}[k];
    scalar tags[];
    foreach() tags[]=(f[]>th);
    int nt=tag(tags);
    double * vv=calloc(nt+1,sizeof(double)), excluded=0., fmin=1., fmax=0.;
    foreach(serial) {
      int id=(int)tags[];
      if(id>0) vv[id]+=2.*pi*f[]*dv(); else excluded+=2.*pi*f[]*dv();
      fmin=min(fmin,f[]); fmax=max(fmax,f[]);
    }
    double vtot=0., vbig=0., sm=0.;
    for(int j=1;j<=nt;j++){vtot+=vv[j];vbig=max(vbig,vv[j]);sm+=pow(max(0.,vv[j]),2./3.);}
    fprintf(stdout,"COMP lev=%d tol=%.3g L=%.3g t=%.8g threshold=%.3g n=%d excluded=%.12g vmax=%.12g deq32=%.12g fmin=%.12g fmax=%.12g volumes=",lev,TOLERANCE,L0,t,th,nt,excluded,vbig,sm>0.?pow(6./pi,1./3.)*vtot/sm:0.,fmin,fmax);
    for(int j=1;j<=nt;j++)fprintf(stdout,"%s%.12g",j==1?"":",",vv[j]);
    fprintf(stdout,"\n");free(vv);
  }
  fflush(stdout);
}
event end(t=.075){return 1;}
