/* Rigorous delay-robustness certificate for the B8 type-III loop.
   Interval arithmetic: round-to-nearest then widen each result by one ulp outward. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
static time_t T0; static double DEADLINE=1e18; static int timedout=0;
typedef struct {double lo,hi;} I;
static I mk(double a,double b){I r={a,b};return r;}
static double dn(double x){return nextafter(x,-INFINITY);} static double up(double x){return nextafter(x,INFINITY);}
static I add(I a,I b){return mk(dn(a.lo+b.lo),up(a.hi+b.hi));}
static I sub(I a,I b){return mk(dn(a.lo-b.hi),up(a.hi-b.lo));}
static I mul(I a,I b){double p[4]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};double l=p[0],h=p[0];for(int i=1;i<4;i++){if(p[i]<l)l=p[i];if(p[i]>h)h=p[i];}return mk(dn(l),up(h));}
static I neg(I a){return mk(-a.hi,-a.lo);}
static I sq(I a){ if(a.lo>=0) return mk(dn(a.lo*a.lo),up(a.hi*a.hi)); if(a.hi<=0) return mk(dn(a.hi*a.hi),up(a.lo*a.lo)); double m=fmax(-a.lo,a.hi); return mk(0,up(m*m));}
static I divq(double p,double q){ /* p/q rational, both exact doubles */ double x=p/q; return mk(dn(x),up(x));}
static I cst(double a){return mk(a,a);}
static I WI,WZ,WP; /* exact rationals enclosed */
static double TAU; static long cells=0, fails=0; static double phase_min_slack=1e9;
/* params: L,C,r,RL,g,V ; w */
typedef struct {I p[7];} Box; /* p[6]=omega */
static int maxdepth=60;
static void coeffs(const Box*b, I a[6], I n[4]){
  I L=b->p[0],C=b->p[1],r=b->p[2],RL=b->p[3],g=b->p[4],V=b->p[5];
  I Le=mul(L,divq(1,3));
  I rg1=add(cst(1),mul(r,g));
  I d2=mul(mul(Le,C),rg1), d1=add(add(mul(Le,g),mul(mul(RL,C),rg1)),mul(r,C)), d0=add(cst(1),mul(RL,g));
  /* (1+s/wp)^2 = 1 + e1 s + e2 s^2 */
  I invwp=mk(dn(1.0/WP.hi),up(1.0/WP.lo)); I e1=mul(cst(2),invwp), e2=sq(invwp);
  /* q = (1+e1 s+e2 s^2)(d0+d1 s+d2 s^2) -> q0..q4 ; D0 = s q => a1..a5 */
  a[0]=cst(0);
  a[1]=d0; a[2]=add(d1,mul(e1,d0)); a[3]=add(add(d2,mul(e1,d1)),mul(e2,d0)); a[4]=add(mul(e1,d2),mul(e2,d1)); a[5]=mul(e2,d2);
  I invwz=mk(dn(1.0/WZ.hi),up(1.0/WZ.lo)); I f1=mul(cst(2),invwz), f2=sq(invwz);
  I k=mul(WI,V), rc=mul(r,C);
  n[0]=k; n[1]=mul(k,add(rc,f1)); n[2]=mul(k,add(f2,mul(rc,f1))); n[3]=mul(k,mul(rc,f2));
}
/* evaluate poly at j*w: returns Re, Im */
static void evalj(const I*c,int deg,I w,I*re,I*im){
  I R=cst(0),Im=cst(0),wp=cst(1);
  for(int k=0;k<=deg;k++){
    I t=mul(c[k],wp);
    switch(k%4){case 0:R=add(R,t);break;case 1:Im=add(Im,t);break;case 2:R=sub(R,t);break;case 3:Im=sub(Im,t);break;}
    wp=mul(wp,w);
  }
  *re=R;*im=Im;
}
static I cosI(I x){ /* x>=0 : 1-x^2/2+x^4/24-x^6/720 <= cos <= ...+x^8/40320 */
  I x2=sq(x),x4=sq(x2),x6=mul(x4,x2),x8=sq(x4);
  I base=add(sub(cst(1),mul(x2,divq(1,2))),sub(mul(x4,divq(1,24)),mul(x6,divq(1,720))));
  return mk(base.lo, add(base,mul(x8,divq(1,40320))).hi);
}
static I sinI(I x){ /* x - x^3/6 + x^5/120 - x^7/5040 <= sin <= ... + x^9/362880 */
  I x2=sq(x),x3=mul(x2,x),x5=mul(x3,x2),x7=mul(x5,x2),x9=mul(x7,x2);
  I base=add(sub(x,mul(x3,divq(1,6))),sub(mul(x5,divq(1,120)),mul(x7,divq(1,5040))));
  return mk(base.lo, add(base,mul(x9,divq(1,362880))).hi);
}
static int test(const Box*b){
  I a[6],n[4],Dr,Di,Nr,Ni; coeffs(b,a,n);
  evalj(a,5,b->p[6],&Dr,&Di); evalj(n,3,b->p[6],&Nr,&Ni);
  I D2=add(sq(Dr),sq(Di)), N2=add(sq(Nr),sq(Ni));
  if(N2.hi<D2.lo || N2.lo>D2.hi) return 1;
  /* phase test: Z = -D0*conj(N) */
  I Zr=neg(add(mul(Dr,Nr),mul(Di,Ni))), Zi=neg(sub(mul(Di,Nr),mul(Dr,Ni)));
  double w1=b->p[6].hi; I th=mul(cst(w1),cst(TAU));
  if(th.hi>=3.0) return 0;
  if(Zi.lo>0) return 1;
  if(Zi.hi<0){ I c=cosI(th),s=sinI(th); /* Im(Z e^{j th}) = Zi c + Zr s */
     I v=add(mul(Zi,c),mul(Zr,s)); if(v.hi<0) return 1; }
  return 0;
}
static double R0[6];
static double width(const Box*b,int i){ if(i==6) return log(b->p[6].hi/b->p[6].lo)/log(1.05); return (b->p[i].hi-b->p[i].lo)/R0[i]*8; }
static void rec(Box b,int depth){
  if(timedout) return;
  cells++;
  if((cells&65535)==0 && difftime(time(NULL),T0)>DEADLINE){timedout=1;return;}
  if(test(&b)) return;
  if(depth>=maxdepth){ fails++; if(fails<10) fprintf(stderr,"FAIL w=[%g,%g] L=%g C=%g r=%g RL=%g g=%g V=%g\n",b.p[6].lo,b.p[6].hi,b.p[0].lo,b.p[1].lo,b.p[2].lo,b.p[3].lo,b.p[4].lo,b.p[5].lo); return; }
  int best=0; double bw=-1; for(int i=0;i<7;i++){double w=width(&b,i); if(w>bw){bw=w;best=i;}}
  Box b1=b,b2=b; double m = best==6? sqrt(b.p[6].lo*b.p[6].hi) : 0.5*(b.p[best].lo+b.p[best].hi);
  b1.p[best].hi=m; b2.p[best].lo=m; rec(b1,depth+1); rec(b2,depth+1);
}
int main(int argc,char**argv){
  /* usage: b8delay tau wlo whi [maxdepth] [mode 0=cells,1=tails] [deadline_s] */
  TAU=up(argc>1?atof(argv[1]):5e-6); double wlo=argc>2?atof(argv[2]):1.0, whi=argc>3?atof(argv[3]):1e9;
  if(argc>4) maxdepth=atoi(argv[4]); int mode=argc>5?atoi(argv[5]):2; if(argc>6) DEADLINE=atof(argv[6]);
  T0=time(NULL);
  WI=divq(3248042325.0,2885794.0); WZ=divq(2130000.0,113.0); WP=divq(71000000.0,113.0);
  Box b; b.p[0]=mk(dn(17.6e-6),up(26.4e-6)); b.p[1]=mk(dn(176e-6),up(400e-6)); b.p[2]=mk(dn(2e-3),up(30e-3));
  b.p[3]=mk(0,up(15e-3)); b.p[4]=mk(0,1.25); b.p[5]=mk(44,52); b.p[6]=mk(wlo,whi);
  for(int i=0;i<6;i++) R0[i]=b.p[i].hi-b.p[i].lo;
  int tails_ok=1;
  if(mode>=1){
    { Box c=b; c.p[6]=mk(0,wlo); if(!test(&c)) tails_ok=0; }
    { I a[6],n[4]; coeffs(&b,a,n); I W2=sq(cst(whi)); I W3=mul(W2,cst(whi)); I W4=sq(W2);
      double c=dn(dn(a[5].lo - up(a[3].hi/W2.lo)) - up(a[1].hi/W4.lo));
      double sn=up(up(up(up(n[0].hi/W3.lo)+up(n[1].hi/W2.lo))+up(n[2].hi/whi))+n[3].hi);
      if(!(c>0 && W2.lo*c > sn)) tails_ok=0; }
  }
  if(mode!=1) rec(b,0);
  printf("{\"tau\": %.17g, \"wlo\": %.17g, \"whi\": %.17g, \"mode\": %d, \"cells\": %ld, \"fails\": %ld, \"complete\": %s, \"tails_ok\": %s, \"seconds\": %.0f}\n",
    TAU,wlo,whi,mode,cells,fails,timedout?"false":"true",tails_ok?"true":"false",difftime(time(NULL),T0));
  return (fails||timedout||!tails_ok)?1:0;
}
