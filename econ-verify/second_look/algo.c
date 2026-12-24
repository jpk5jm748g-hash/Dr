/* Self-learning pricing programs (Q-learning, memory of one period) with and without the rule of Theorem 13.
   Logit demand and learning as in Calvano, Calzolari, Denicolo and Pastorello (2020): a=2, a0=0, mu=1/4, cost 1, delta=.95, alpha=.15. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define M 22
static uint64_t s[2];static inline uint64_t nx(){uint64_t a=s[0],b=s[1],r=a+b;b^=a;s[0]=((a<<24)|(a>>40))^b^(b<<16);s[1]=(b<<37)|(b>>27);return r;}
static inline double U(){return (nx()>>11)*0x1p-53;}
static double mu=.25,a=2,P[M],pi[2][M][M];static double cost[2]={1,1};
static double dem(int k,double p1,double p2){double e1=exp((a-p1)/mu),e2=exp((a-p2)/mu);return (k?e2:e1)/(e1+e2+1);}
static double Dk(int k,double z,double o){return k?dem(1,o,z):dem(0,z,o);}
int main(int c,char**v){
  int sess=atoi(v[1]);double beta=atof(v[2]);cost[1]=atof(v[3]);double err=atof(v[4]);int rini=atoi(v[5]);double p0=1.925;
  printf("-- learning decay %g, error of the charge up to %.0f percent, %s start\n",beta,100*err,rini?"random":"usual");
  for(int i=0;i<M;i++)P[i]=.95+.05*i;
  double Q0[2]={dem(0,p0,p0),dem(1,p0,p0)};
  for(int rule=0;rule<3;rule++){            /* 0 none; 1 full rule; 2 top-up only, no charge */
    for(int k=0;k<2;k++)for(int j=0;j<M;j++){double best=-1e9;
      for(int i=0;i<M;i++){double p=P[i],o=P[j],D=Dk(k,p,o);
        if(!rule)pi[k][i][j]=(p-cost[k])*D;
        else{double T=0;int n=400;for(int q=0;q<n;q++){double z=p+(p0-p)*(q+.5)/n;T+=(Dk(k,z,o)-Q0[k])*(p0-p)/n;}
          pi[k][i][j]=(p-cost[k])*(D-Q0[k])+T;}
        if(pi[k][i][j]>best)best=pi[k][i][j];}
      if(rule==1){s[0]=12345+j*77+k*991;s[1]=999+j;for(int i=0;i<20;i++)nx();best*=1+err*(2*U()-1);for(int i=0;i<M;i++)pi[k][i][j]-=best;}}
    double sp[2]={0,0},sw=0,sg=0,sg2=0,smin=9,smax=0;double fund=0;long conv=0;double its=0;
    double (*Q)[M][M][M]=malloc(sizeof(double)*2*M*M*M);
    for(int r=0;r<sess;r++){
      s[0]=88172645463325252ULL+r*7919+rule;s[1]=0x9E3779B97F4A7C15ULL*(r+1);for(int i=0;i<20;i++)nx();
      double al=.15,de=.95;int st[2]={nx()%M,nx()%M};static int pol[2][M][M];
      for(int k=0;k<2;k++)for(int x=0;x<M;x++)for(int y=0;y<M;y++){int b=0;for(int i=0;i<M;i++){double m=0;for(int j=0;j<M;j++)m+=pi[k][i][j];if(rini)m=M*(rule==1?-.3*U():.3*U());Q[k][x][y][i]=m/M/(1-de);if(Q[k][x][y][i]>Q[k][x][y][b])b=i;}pol[k][x][y]=b;}
      long stable=0,t;double eps=1,dec=exp(-beta);
      for(t=0;t<60000000L&&stable<100000;t++){int act[2];
        for(int k=0;k<2;k++)act[k]=U()<eps?(int)(U()*M):pol[k][st[0]][st[1]];eps*=dec;int ch=0;
        for(int k=0;k<2;k++){double*q=Q[k][st[0]][st[1]];int i=act[k];double nv=Q[k][act[0]][act[1]][pol[k][act[0]][act[1]]];
          q[i]=(1-al)*q[i]+al*(pi[k][i][act[1-k]]+de*nv);int b=pol[k][st[0]][st[1]];
          if(i==b){for(int j=0;j<M;j++)if(q[j]>q[b])b=j;}else if(q[i]>q[b])b=i;
          if(b!=pol[k][st[0]][st[1]]){pol[k][st[0]][st[1]]=b;ch=1;}}
        st[0]=act[0];st[1]=act[1];stable=ch?0:stable+1;}
      its+=t;conv+=stable>=100000;double m[2]={0,0},W=0;int n=1000;
      for(int g=0;g<n;g++){int x=pol[0][st[0]][st[1]],y=pol[1][st[0]][st[1]];st[0]=x;st[1]=y;m[0]+=P[x]/n;m[1]+=P[y]/n;
        double e=exp((a-P[x])/mu)+exp((a-P[y])/mu);W+=(mu*log(1+e)+(P[x]-cost[0])*dem(0,P[x],P[y])+(P[y]-cost[1])*dem(1,P[x],P[y]))/n;}
      sp[0]+=m[0];sp[1]+=m[1];sw+=W;double av=(m[0]+m[1])/2;sg2+=av*av;sg+=av;if(av<smin)smin=av;if(av>smax)smax=av;}
    double e=exp((a-cost[0])/mu)+exp((a-cost[1])/mu),Wb=mu*log(1+e);e=2*exp((a-p0)/mu);double W0=mu*log(1+e)+(p0-cost[0])*Q0[0]+(p0-cost[1])*Q0[1];
    printf("%-22s costs 1 and %.2f: mean prices %.3f %.3f (session averages from %.3f to %.3f, sd %.3f); share of possible gain over joint monopoly prices %.3f; settled %ld of %d, %.1f million periods\n",rule==0?"no rule":rule==1?"rule of Theorem 13":"top-up without charge",cost[1],sp[0]/sess,sp[1]/sess,smin,smax,sqrt(fmax(0,sg2/sess-sg*sg/sess/sess)),(sw/sess-W0)/(Wb-W0),conv,sess,its/sess/1e6);fflush(stdout);
  }}
