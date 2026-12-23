/* minimal interval arithmetic: every result inflated outward by 2 ulp (nextafter) ;
   assumption: IEEE double basic ops correctly rounded; erfc/exp from glibc within a few ulp,
   covered by explicit absolute slack 1e-13 on Phi and relative 1e-13 on phi. */
#include <math.h>
typedef struct {double lo,hi;} I;
static inline double dn(double x){return nextafter(nextafter(x,-INFINITY),-INFINITY);}
static inline double upp(double x){return nextafter(nextafter(x,INFINITY),INFINITY);}
static inline I mk(double a,double b){I r={a,b};return r;}
static inline I add(I a,I b){return mk(dn(a.lo+b.lo),upp(a.hi+b.hi));}
static inline I sub(I a,I b){return mk(dn(a.lo-b.hi),upp(a.hi-b.lo));}
static inline I mul(I a,I b){double p[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};double l=p[0],h=p[0];
  for(int i=1;i<4;i++){if(p[i]<l)l=p[i];if(p[i]>h)h=p[i];} return mk(dn(l),upp(h));}
static inline I scal(double c,I a){return mul(mk(c,c),a);}
static inline I Phi(I y){ double l=0.5*erfc(-y.lo/sqrt(2.0))-1e-13, h=0.5*erfc(-y.hi/sqrt(2.0))+1e-13;
  if(l<0)l=0; if(h>1)h=1; return mk(l,h);}
static inline double phis(double t){return exp(-0.5*t*t)/sqrt(2*M_PI);}
static inline I phi(I y){ double a=fabs(y.lo),b=fabs(y.hi); double far=a>b?a:b; double near=(y.lo<=0&&y.hi>=0)?0:(a<b?a:b);
  return mk(phis(far)*(1-1e-13),phis(near)*(1+1e-13)); }
