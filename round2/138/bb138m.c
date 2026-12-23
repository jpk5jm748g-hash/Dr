/* Branch-and-bound with monotonicity test: proves J(theta) >= m* = min over listed optimal corners,
   for all theta in the reduced domain (beta1,beta2 >= 0).  See bb138.c for the vertex relaxation. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NOMAIN
#include "deriv138.c"
#define PHI_SLACK 1e-13
#define MARGIN 1e-12
typedef struct { double lo[9], hi[9]; } Box;
static double philo(double l){ double v=0.5*erfc(-l/sqrt(2.0))-PHI_SLACK; return v<0?0:v; }
static double phihi(double l){ double v=0.5*erfc(-l/sqrt(2.0))+PHI_SLACK; return v>1?1:v; }
static void prange(const double*lo,const double*hi,const int c[3],double*pl,double*ph){
  double a=0,b=0; for(int i=0;i<3;i++){ if(c[i]>0){a+=lo[i];b+=hi[i];} else {a-=hi[i];b-=lo[i];} }
  *pl=philo(a); *ph=phihi(b);
}
static double lbound(const Box*B){
  double P1[4][2],P2[4][2],O[4][2];
  for(int x=0;x<4;x++){ int c[3]={X[x][0],X[x][1],1};
    prange(B->lo,B->hi,c,&P1[x][0],&P1[x][1]); prange(B->lo+3,B->hi+3,c,&P2[x][0],&P2[x][1]); }
  for(int h=0;h<4;h++){ int c[3]={X[h][0],X[h][1],1}; prange(B->lo+6,B->hi+6,c,&O[h][0],&O[h][1]); }
  double V1[16][4],V2[16][4];
  for(int a=0;a<16;a++) for(int x=0;x<4;x++){ int bit=(a>>(3-x))&1; V1[a][x]=P1[x][bit]; V2[a][x]=P2[x][bit]; }
  double best=1e9; int pos[2]={0,3},neg[2]={1,2};
  for(int a=0;a<16;a++) for(int b=0;b<16;b++){
    double e=0;
    for(int s=0;s<2;s++) for(int t=0;t<2;t++){
      int h=s*2+t; double A=0,Bn=0;
      for(int k=0;k<2;k++){ int x=pos[k]; double q1=s?1-V1[a][x]:V1[a][x], q2=t?1-V2[b][x]:V2[b][x]; A+=q1*q2; }
      for(int k=0;k<2;k++){ int x=neg[k]; double q1=s?1-V1[a][x]:V1[a][x], q2=t?1-V2[b][x]:V2[b][x]; Bn+=q1*q2; }
      double lo=O[h][0],hi=O[h][1];
      double e1=A*(1-lo)+Bn*lo, e2=A*(1-hi)+Bn*hi; e+= e1<e2?e1:e2;
    }
    e/=4; if(e<best) best=e;
  }
  return best-MARGIN;
}
/* interval value of J at a point (upper enclosure) */
static I Jint(const double*p){
  I th[9]; for(int d=0;d<9;d++) th[d]=mk(p[d],p[d]);
  I Pp[2][4]; I one=mk(1,1);
  for(int i=0;i<2;i++)for(int x=0;x<4;x++) Pp[i][x]=Phi(add(add(scal(X[x][0],th[3*i]),scal(X[x][1],th[3*i+1])),th[3*i+2]));
  I e=mk(0,0);
  for(int h=0;h<4;h++){ I A=mk(0,0),B=mk(0,0);
    for(int x=0;x<4;x++){ I q0= X[h][0]==1?Pp[0][x]:sub(one,Pp[0][x]); I q1= X[h][1]==1?Pp[1][x]:sub(one,Pp[1][x]);
      I qq=mul(q0,q1); if(ISPOS[x]) A=add(A,qq); else B=add(B,qq); }
    I o=Phi(add(add(scal(X[h][0],th[6]),scal(X[h][1],th[7])),th[8]));
    e=add(e,add(mul(A,sub(one,o)),mul(B,o))); }
  return scal(0.25,e);
}
static const double C4[4][9]={{-1,-1,1,1,1,1,-1,-1,1},{-1,1,1,1,-1,1,1,1,-1},{1,-1,1,-1,1,1,1,1,-1},{1,1,1,-1,-1,1,-1,-1,1}};
int main(int argc,char**argv){
  double minw=argc>1?atof(argv[1]):1.0/4096;
  double U=0,Lc=1;
  for(int k=0;k<4;k++){ I v=Jint(C4[k]); printf("corner %d J in [%.15f, %.15f]\n",k,v.lo,v.hi); if(v.hi>U)U=v.hi; if(v.lo<Lc)Lc=v.lo; }
  printf("target U = %.15f\n",U);
  long cap=1<<22; Box*st=malloc(sizeof(Box)*cap); long sp=0;
  double E[5]; for(int i=0;i<=4;i++) E[i]=-1+0.5*i;
  for(int i1=0;i1<4;i1++)for(int j1=0;j1<4;j1++)for(int k1=2;k1<4;k1++)
  for(int i2=0;i2<4;i2++)for(int j2=0;j2<4;j2++)for(int k2=2;k2<4;k2++)
  for(int i3=0;i3<4;i3++)for(int j3=0;j3<4;j3++)for(int k3=0;k3<4;k3++){
    int id[9]={i1,j1,k1,i2,j2,k2,i3,j3,k3}; Box b; for(int d=0;d<9;d++){b.lo[d]=E[id[d]];b.hi[d]=E[id[d]+1];} st[sp++]=b; }
  long leafA=0,leafM=0,leafC=0,splits=0;
  while(sp>0){
    Box b=st[--sp];
    if(lbound(&b)>=U){ leafA++; continue; }
    /* monotonicity reduction */
    I th[9],g[9]; for(int d=0;d<9;d++) th[d]=mk(b.lo[d],b.hi[d]); grad(th,g);
    Box f=b; int red=0;
    for(int d=0;d<9;d++){ if(g[d].lo>0){ f.hi[d]=f.lo[d]; red++; } else if(g[d].hi<0){ f.lo[d]=f.hi[d]; red++; } }
    if(red>0){
      if(red==9){ int iscorner=-1; for(int k=0;k<4;k++){ int ok=1; for(int d=0;d<9;d++) if(f.lo[d]!=C4[k][d]) ok=0; if(ok) iscorner=k; }
        if(iscorner>=0){ leafC++; continue; } }
      if(lbound(&f)>=U){ leafM++; continue; }
    }
    double ws[3]; for(int k=0;k<3;k++){ ws[k]=0; for(int d=0;d<3;d++){ double w=b.hi[3*k+d]-b.lo[3*k+d]; if(w>ws[k]) ws[k]=w; } }
    int k=0; for(int kk=1;kk<3;kk++) if(ws[kk]>ws[k]) k=kk;
    if(ws[k]<minw){ printf("FAIL box:"); for(int d=0;d<9;d++) printf(" [%.6g,%.6g]",b.lo[d],b.hi[d]); printf("\n");
      printf(" grad:"); for(int d=0;d<9;d++) printf(" [%.3g,%.3g]",g[d].lo,g[d].hi); printf("\n"); return 1; }
    int dd=3*k; for(int d=1;d<3;d++) if(b.hi[3*k+d]-b.lo[3*k+d]>b.hi[dd]-b.lo[dd]) dd=3*k+d;
    double m=0.5*(b.lo[dd]+b.hi[dd]); Box c1=b,c2=b; c1.hi[dd]=m; c2.lo[dd]=m;
    if(sp+2>=cap){ cap*=2; st=realloc(st,sizeof(Box)*cap); }
    st[sp++]=c1; st[sp++]=c2; splits++;
    if(splits%10000000==0){ fprintf(stderr,"splits %ld stack %ld\n",splits,sp); }
  }
  printf("CERTIFIED J >= min over 4 corners everywhere. leaves: relax %ld, monotone-face %ld, corner %ld; splits %ld\n",leafA,leafM,leafC,splits);
  printf("hence J* in [%.15f, %.15f]\n",Lc,U);
  return 0;
}
