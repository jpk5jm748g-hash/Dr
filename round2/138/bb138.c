/* Rigorous branch-and-bound lower bound for the 9-parameter XOR error J* (paper 138, Thm 54 model).
   Same algorithm as the exact-rational Python version; Phi endpoints from libm erfc with an
   absolute outward slack PHI_SLACK (assumption: glibc erfc error <= a few ulp, i.e. < 1e-15 absolute
   on [0,2]); vertex sums with deducted MARGIN.  Box endpoints are dyadic, logit endpoints exact in double. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PHI_SLACK 1e-13
#define MARGIN 1e-12
typedef struct { double lo[9], hi[9]; } Box;  /* 0-2 neuron1 (w1,w2,beta), 3-5 neuron2, 6-8 output (v1,v2,gamma) */
static double philo(double l){ double v=0.5*erfc(-l/sqrt(2.0))-PHI_SLACK; return v<0?0:v; }
static double phihi(double l){ double v=0.5*erfc(-l/sqrt(2.0))+PHI_SLACK; return v>1?1:v; }
static const int X[4][2]={{1,1},{1,-1},{-1,1},{-1,-1}};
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
  double best=1e9;
  for(int a=0;a<16;a++) for(int b=0;b<16;b++){
    double e=0;
    for(int s=0;s<2;s++) for(int t=0;t<2;t++){
      int h=s*2+t; double A=0,Bn=0;
      /* POS = inputs 0,3 ; NEG = inputs 1,2 */
      int pos[2]={0,3},neg[2]={1,2};
      for(int k=0;k<2;k++){ int x=pos[k]; double q1=s?1-V1[a][x]:V1[a][x], q2=t?1-V2[b][x]:V2[b][x]; A+=q1*q2; }
      for(int k=0;k<2;k++){ int x=neg[k]; double q1=s?1-V1[a][x]:V1[a][x], q2=t?1-V2[b][x]:V2[b][x]; Bn+=q1*q2; }
      double lo=O[h][0],hi=O[h][1];
      double e1=A*(1-lo)+Bn*lo, e2=A*(1-hi)+Bn*hi; e+= e1<e2?e1:e2;
    }
    e/=4; if(e<best) best=e;
  }
  return best-MARGIN;
}
int main(int argc,char**argv){
  double target=atof(argv[1]); int N0=4; double minw=1.0/1024; if(argc>2) minw=atof(argv[2]);
  long cap=1<<22; Box*st=malloc(sizeof(Box)*cap); long sp=0;
  double E[5]; for(int i=0;i<=N0;i++) E[i]=-1+2.0*i/N0;
  for(int i1=0;i1<4;i1++)for(int j1=0;j1<4;j1++)for(int k1=2;k1<4;k1++)
  for(int i2=0;i2<4;i2++)for(int j2=0;j2<4;j2++)for(int k2=2;k2<4;k2++)
  for(int i3=0;i3<4;i3++)for(int j3=0;j3<4;j3++)for(int k3=0;k3<4;k3++){
    int id[9]={i1,j1,k1,i2,j2,k2,i3,j3,k3}; Box b; for(int d=0;d<9;d++){b.lo[d]=E[id[d]];b.hi[d]=E[id[d]+1];} st[sp++]=b; }
  long leaves=0,splits=0; double worst=1;
  while(sp>0){
    Box b=st[--sp]; double lb=lbound(&b);
    if(lb>=target){ leaves++; if(lb<worst) worst=lb; continue; }
    /* split: block with largest max-side, then its widest coordinate (first maximal, as in Python) */
    double ws[3]; for(int k=0;k<3;k++){ ws[k]=0; for(int d=0;d<3;d++){ double w=b.hi[3*k+d]-b.lo[3*k+d]; if(w>ws[k]) ws[k]=w; } }
    int k=0; for(int kk=1;kk<3;kk++) if(ws[kk]>ws[k]) k=kk;
    if(ws[k]<minw){ printf("FAIL lb=%.12f box:",lb); for(int d=0;d<9;d++) printf(" [%g,%g]",b.lo[d],b.hi[d]); printf("\n"); return 1; }
    int dd=3*k; for(int d=1;d<3;d++) if(b.hi[3*k+d]-b.lo[3*k+d]>b.hi[dd]-b.lo[dd]) dd=3*k+d;
    double m=0.5*(b.lo[dd]+b.hi[dd]); Box c1=b,c2=b; c1.hi[dd]=m; c2.lo[dd]=m;
    if(sp+2>=cap){ cap*=2; st=realloc(st,sizeof(Box)*cap); }
    st[sp++]=c1; st[sp++]=c2; splits++;
    if(splits%10000000==0){ fprintf(stderr,"splits %ld stack %ld\n",splits,sp); }
  }
  printf("target %.6f CERTIFIED leaves %ld splits %ld min_leaf %.12f\n",target,leaves,splits,worst);
  return 0;
}
