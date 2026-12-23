#include <stdio.h>
#include <stdlib.h>
#define NOMAIN
#include "deriv138.c"
double Jd(const double*p){ /* plain double J */
  double e=0; for(int h=0;h<4;h++){ double A=0,B=0; for(int x=0;x<4;x++){ double q=1; for(int i=0;i<2;i++){ double y=X[x][0]*p[3*i]+X[x][1]*p[3*i+1]+p[3*i+2]; double P=0.5*erfc(-y/sqrt(2.)); q*= X[h][i]==1?P:1-P;} if(ISPOS[x])A+=q; else B+=q; }
   double z=X[h][0]*p[6]+X[h][1]*p[7]+p[8]; double o=0.5*erfc(-z/sqrt(2.)); e+=A*(1-o)+B*o; } return e/4; }
int main(){ srand(7); double maxerr=0; for(int t=0;t<1000;t++){ double p[9]; I th[9],g[9]; for(int d=0;d<9;d++){p[d]=2.0*rand()/RAND_MAX-1; th[d]=mk(p[d],p[d]);} grad(th,g);
  for(int d=0;d<9;d++){ double a[9],b[9]; for(int k=0;k<9;k++){a[k]=p[k];b[k]=p[k];} a[d]+=1e-5;b[d]-=1e-5; double fd=(Jd(a)-Jd(b))/2e-5; double m=0.5*(g[d].lo+g[d].hi); if(fabs(fd-m)>maxerr)maxerr=fabs(fd-m); if(fd<g[d].lo-1e-8||fd>g[d].hi+1e-8) printf("outside!\n"); } }
  printf("max |fd - grad| = %g\n",maxerr); }
