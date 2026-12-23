/* Rigorous interval enclosure of all 9 partial derivatives of J on a box. */
#include <stdio.h>
#include <stdlib.h>
#include "iv.h"
static const int X[4][2]={{1,1},{1,-1},{-1,1},{-1,-1}};
static const int ISPOS[4]={1,0,0,1};
/* th: 9 intervals; g: out 9 intervals */
void grad(const I*th,I*g){
  I y[2][4],Pp[2][4],ph[2][4];
  for(int i=0;i<2;i++)for(int x=0;x<4;x++){
    y[i][x]=add(add(scal(X[x][0],th[3*i]),scal(X[x][1],th[3*i+1])),th[3*i+2]);
    Pp[i][x]=Phi(y[i][x]); ph[i][x]=phi(y[i][x]); }
  I one=mk(1,1);
  for(int d=0;d<9;d++) g[d]=mk(0,0);
  for(int h=0;h<4;h++){
    int hs[2]={X[h][0],X[h][1]};
    I z=add(add(scal(hs[0],th[6]),scal(hs[1],th[7])),th[8]);
    I o=Phi(z), oz=phi(z);
    I A=mk(0,0),B=mk(0,0);
    I dA[6],dB[6]; for(int k=0;k<6;k++){dA[k]=mk(0,0);dB[k]=mk(0,0);}
    for(int x=0;x<4;x++){
      I q[2]; for(int i=0;i<2;i++) q[i]= hs[i]==1?Pp[i][x]:sub(one,Pp[i][x]);
      I qq=mul(q[0],q[1]);
      if(ISPOS[x]) A=add(A,qq); else B=add(B,qq);
      int c[3]={X[x][0],X[x][1],1};
      for(int i=0;i<2;i++) for(int dd=0;dd<3;dd++){
        I t=mul(scal(hs[i]*c[dd],ph[i][x]),q[1-i]);
        if(ISPOS[x]) dA[3*i+dd]=add(dA[3*i+dd],t); else dB[3*i+dd]=add(dB[3*i+dd],t);
      }
    }
    /* e_h = A(1-o)+B o */
    I om=sub(one,o);
    for(int k=0;k<6;k++) g[k]=add(g[k],add(mul(dA[k],om),mul(dB[k],o)));
    int ch[3]={hs[0],hs[1],1};
    I BA=sub(B,A);
    for(int dd=0;dd<3;dd++) g[6+dd]=add(g[6+dd],scal(ch[dd],mul(BA,oz)));
  }
  for(int d=0;d<9;d++) g[d]=scal(0.25,g[d]);
}
/* certify sign condition on corner box of side s around corner c (entries +-1), recursive split */
long nb=0;
int cert(I*th,const int*c,int depth){
  I g[9]; grad(th,g); nb++;
  int ok=1; for(int d=0;d<9;d++){ if(c[d]>0){ if(!(g[d].hi<0)) ok=0; } else { if(!(g[d].lo>0)) ok=0; } }
  if(ok) return 1;
  if(depth==0) return 0;
  int dd=0; for(int d=1;d<9;d++) if(th[d].hi-th[d].lo>th[dd].hi-th[dd].lo) dd=d;
  double m=0.5*(th[dd].lo+th[dd].hi); I s1[9],s2[9];
  for(int d=0;d<9;d++){s1[d]=th[d];s2[d]=th[d];} s1[dd].hi=m; s2[dd].lo=m;
  return cert(s1,c,depth-1)&&cert(s2,c,depth-1);
}
#ifndef NOMAIN
int main(int argc,char**argv){
  double s=atof(argv[1]); int depth=atoi(argv[2]);
  int C[4][9]={{-1,-1,1,1,1,1,-1,-1,1},{-1,1,1,1,-1,1,1,1,-1},{1,-1,1,-1,1,1,1,1,-1},{1,1,1,-1,-1,1,-1,-1,1}};
  for(int k=0;k<4;k++){ I th[9]; for(int d=0;d<9;d++) th[d]= C[k][d]>0?mk(1-s,1):mk(-1,-1+s);
    I g[9]; I c0[9]; for(int d=0;d<9;d++) c0[d]=mk(C[k][d],C[k][d]); grad(c0,g);
    printf("corner %d grad at corner:",k); for(int d=0;d<9;d++) printf(" [%.5f,%.5f]",g[d].lo,g[d].hi); printf("\n");
    nb=0; int r=cert(th,C[k],depth); printf("corner %d side %g : %s (boxes %ld)\n",k,s,r?"CERTIFIED monotone":"not certified",nb); }
}
#endif
