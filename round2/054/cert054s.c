/* Rigorous interval branch-and-bound: closed-loop close-tone cubic IIP3 proxy >= T (mW) on the 5-D box.
   Interval arithmetic in binary64 with every endpoint widened outward by nextafter after each + - * (IEEE-754 basic ops
   are correctly rounded, so one-ulp outward widening encloses the exact result). Input constants enclosed the same way. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
typedef struct{double a,b;} I;
static I mk(double a,double b){I r={nextafter(a,-INFINITY),nextafter(b,INFINITY)};return r;}
static I pt(double x){return mk(x,x);}
static I add(I x,I y){return mk(x.a+y.a,x.b+y.b);}
static I sub(I x,I y){return mk(x.a-y.b,x.b-y.a);}
static I mul(I x,I y){double p[4]={x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b};double lo=p[0],hi=p[0];for(int i=1;i<4;i++){if(p[i]<lo)lo=p[i];if(p[i]>hi)hi=p[i];}return mk(lo,hi);}
static I sq(I x){if(x.a>=0)return mk(x.a*x.a,x.b*x.b);if(x.b<=0)return mk(x.b*x.b,x.a*x.a);double m=fmax(x.a*x.a,x.b*x.b);return mk(0,m);}
typedef struct{I re,im;} C;
static C cadd(C x,C y){C r={add(x.re,y.re),add(x.im,y.im)};return r;}
static C csub(C x,C y){C r={sub(x.re,y.re),sub(x.im,y.im)};return r;}
static C cmul(C x,C y){C r={sub(mul(x.re,y.re),mul(x.im,y.im)),add(mul(x.re,y.im),mul(x.im,y.re))};return r;}
static C cr(I x){C r={x,pt(0)};return r;}
static I abs2(C x){return add(sq(x.re),sq(x.im));}
static double T;
static I PI2;
/* returns lower bound of  Vst^4|N|^2|P|^6 - (6 Rs m T)^2 |Gs|^6 |D1|^2  (units: f GHz, l nH, caps nF, conductances S, T in W) */
static double bound(I f,I u,I l,I m,I cf){
  I w=mul(PI2,f); C s={pt(0),w};
  I Cg=mk(0.00035,0.00035),Co=mk(0.00025,0.00025);
  I A=add(cf,Cg),B=add(cf,Co);
  I G=add(mul(m,mk(1.0/30,1.0/30)),mk(0.02,0.02));
  C Z=cadd(cr(pt(52)),cmul(s,cr(l)));
  C D1=cadd(cr(pt(1)),cmul(Z,cadd(cr(u),cmul(s,cr(A)))));
  C Gs=cadd(cr(G),cmul(s,cr(B)));
  C N=csub(cr(m),cmul(s,cr(cf)));
  C P=cadd(cmul(D1,Gs),cmul(cmul(Z,s),cmul(cr(cf),N)));
  I V2=mk(0.1225,0.1225); /* exact decimal 0.35^2 enclosed */
  I P2=abs2(P),P6=mul(mul(P2,P2),P2);
  I lhs=mul(mul(mul(V2,V2),abs2(N)),P6);
  I g2=abs2(Gs),g6=mul(mul(g2,g2),g2);
  I k=mul(mul(pt(6*50.0),m),mk(T,T)); I rhs=mul(mul(sq(k),g6),abs2(D1));
  return lhs.a-rhs.b;
}
int main(int argc,char**argv){
  /* usage: cert054s T_W shard nshards deadline_s
     Shard j of K covers f in [1+5j/K, 1+5(j+1)/K] GHz (same double endpoints are used by neighbouring shards,
     and mk() widens each outward, so the union of the K shard boxes contains f in [1,6]). Other 4 coordinates: full box. */
  if(argc<5){fprintf(stderr,"usage: %s T_W shard nshards deadline_s\n",argv[0]);return 2;}
  T=atof(argv[1]); int j=atoi(argv[2]), K=atoi(argv[3]); double deadline=atof(argv[4]);
  PI2=mk(2*3.141592653589793,2*3.1415926535897936);
  double u0=1.0/80,l0=0.82,m0=0.15/1.01;
  double e=1e-14;
  double flo=1.0+5.0*j/K, fhi=1.0+5.0*(j+1)/K; if(j==0)flo=1.0; if(j==K-1)fhi=6.0;
  I box[5]={mk(flo,fhi),mk(u0*0.99*(1-e),u0*1.01*(1+e)),mk(l0*0.99*(1-e),l0*1.01*(1+e)),mk(m0*0.99*(1-e),m0*1.01*(1+e)),mk(0,25e-6*(1+e))};
  double wid[5]={5,u0/50,l0/50,m0/50,25e-6};
  static I st[200000][5]; static int dep[200000]; long sp=0,n=0,leaves=0; double minr=1e300; double done=0; /* certified volume fraction of this shard */
  for(int i=0;i<5;i++)st[0][i]=box[i]; dep[0]=0; sp=1;
  time_t t0=time(NULL); int status=0;
  while(sp){ sp--; I b[5]; for(int i=0;i<5;i++)b[i]=st[sp][i]; int d=dep[sp]; n++;
    double r=bound(b[0],b[1],b[2],b[3],b[4]);
    if(r>0){leaves++; if(r<minr)minr=r; done+=ldexp(1.0,-d); continue;}
    int k=0; double bw=-1; for(int i=0;i<5;i++){double ww=(b[i].b-b[i].a)/wid[i]; if(ww>bw){bw=ww;k=i;}}
    if(bw<1e-9){printf("FAIL: box too small, not certified f=[%.17g,%.17g]\n",b[0].a,b[0].b);status=1;break;}
    double mid=0.5*(b[k].a+b[k].b);
    for(int i=0;i<5;i++){st[sp][i]=b[i];st[sp+1][i]=b[i];} st[sp][k].b=mid; st[sp+1][k].a=mid; dep[sp]=dep[sp+1]=d+1; sp+=2;
    if(sp>199990){printf("FAIL: stack overflow, not certified\n");status=1;break;}
    if((n&((1L<<24)-1))==0){ double el=difftime(time(NULL),t0);
      fprintf(stderr,"boxes %ld leaves %ld certified-fraction %.6f elapsed %.0fs\n",n,leaves,done,el);
      if(el>deadline){printf("TIMEOUT after %.0fs: NOT certified (certified volume fraction %.6f)\n",el,done);status=3;break;} }
  }
  FILE*fo=fopen("result.json","w");
  fprintf(fo,"{\"item\":\"054\",\"T_W\":\"%s\",\"shard\":%d,\"nshards\":%d,\"f_lo\":%.17g,\"f_hi\":%.17g,\"certified\":%s,\"status\":%d,\"boxes\":%ld,\"leaves\":%ld,\"min_lower_residual\":%.6e,\"certified_volume_fraction\":%.9f,\"seconds\":%.0f}\n",
    argv[1],j,K,flo,fhi,status==0?"true":"false",status,n,leaves,minr,done,difftime(time(NULL),t0));
  fclose(fo);
  if(status==0) printf("T=%s W shard %d/%d: CERTIFIED. boxes %ld leaves %ld min lower residual %.3e\n",argv[1],j,K,n,leaves,minr);
  return status;
}
