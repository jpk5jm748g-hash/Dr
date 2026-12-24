// The funded 33-sector economy in ratio form (state K, x, r=m/sqrt K, J, B1, B2, R), all constants exact.
#pragma once
#include "iv.h"
static const ll GW[5]={10000,6065,1353,111,3}, TG[5]={104,106,108,110,112};
template<class T> struct St{T K,x,r,J,B1,B2,Rr,e,d,c,rho; T u[5]; int t;};
template<class T> struct Mg{T gov,i1,i2,debt,settle,K,Rr,J;};   // all must be >=0 (i's are income caps)
template<class T> St<T> init(){St<T> s;s.K=C<T>(117,10);s.x=C<T>(201,468);s.r=C<T>(6,5)/sqrt(s.K);s.J=T(1);s.B1=T(0);s.B2=T(0);s.Rr=C<T>(3753,80);s.t=0;return s;}
// eff, if given, replaces the product s*u so that derivatives can be taken in the effective input
// growth residual (Y_t/Y_{t-1})^2 - gamma_t^2 and, if n is given, the next state; mg collects the other conditions
template<class T> T step(const St<T>&p,const T&u,const T&s,const T&z,St<T>*n,Mg<T>*mg=0,bool idle=false,const T*eff=0){
 int t=p.t; T e=C<T>(967,80)+C<T>(11,32)*u-C<T>(101,400)*(p.B1+p.B2+p.B2), d=C<T>(3,2)-p.x/T(4), f(1);
 if(!idle){ // memory: (H+Z)/8 = sum_i a_i u_{t-i}
  ll gs=0;T hs(0);for(int i=0;i<=t;i++){gs+=GW[i];hs=hs+C<T>(1,i+1);} T me(0);
  for(int i=0;i<=t;i++)me=me+(C<T>(1,i+1)/hs+C<T>(GW[i],gs))*(i?p.u[t-i]:u);
  T jj=T(1)-T(1)/(T(1)+p.J); f=T(1)+C<T>(3,10)*z*jj*(eff?*eff:s*u)*(T(1)+me/T(8));}
 T G; if(idle)G=T(0); else if(t==0){T Y1=T(4)*p.r*p.r*f*f*e*p.K*p.K/d;G=Y1/T(441)-C<T>(TG[0]*TG[0],10000);}
 else G=f*f*(e/p.e)*(p.d/d)*p.rho-C<T>(TG[t]*TG[t],10000);
 if(!n)return G;
 T c1=C<T>(159,20)+C<T>(3,8)*u+C<T>(101,100)*p.B1, c2=C<T>(237,20)-C<T>(7,8)*u+C<T>(101,100)*p.B2;
 T a=e/d; T I1=c1+a*p.x, I2=c2+a*(T(1)-p.x), b1=C<T>(3,100)*I1, b2=I2/T(25), tx=C<T>(1,5)+u/T(2), M=C<T>(101,100)*(p.B1+p.B2);
 T gv=tx+b1+b2-M, v1=I1/T(8), v2=I2/T(10), rt=sqrt(d/e), rp=p.r*f, c=(v1+v2)*rt, w=c*rp, rho=C<T>(3,4)+w, th=w/rho, om=v1/(v1+v2);
 n->x=p.x+th*(om-p.x); {auto&X=val(n->x);X=cap(X,hull(val(const_cast<T&>(p.x)),val(om)));if(X.l>X.h)throw Bad();}
 T q=rp*p.K*rt; n->K=p.K*rho; n->r=rp/sqrt(rho); n->J=C<T>(4,5)*p.J+gv*q/T(2); n->Rr=C<T>(9,10)*p.Rr+(I1/T(16)+I2/T(20)+gv/T(4))*q;
 n->B1=b1;n->B2=b2;n->e=e;n->d=d;n->c=c;n->rho=rho;for(int i=0;i<t&&i<5;i++)n->u[i]=p.u[i]; if(t<5)n->u[t]=u; n->t=t+1;
 if(mg){T Qn=T(2)*a; mg->gov=gv;mg->i1=T(32)-I1;mg->i2=T(24)-I2;mg->debt=C<T>(13,50)*Qn-b1-b2;mg->settle=p.Rr*(C<T>(7,5)+u/T(10))-(C<T>(9,4)*Qn+tx+M+b1+b2+u/T(2)+C<T>(1,5));mg->K=n->K;mg->Rr=n->Rr;mg->J=n->J;
  if(!(val(I1).l>0&&val(I2).l>0))throw Bad();}
 return G;}
template<class T> double mlow(Mg<T>&m){double a=1e9;for(T*q=&m.gov;q<=&m.J;q++)a=std::min(a,(double)val(*q).l);return a;}
// word scores from the 33 delays and weights 23 j min(66(j+2),55(j+3),60(j+1))
static const ll WW=17801080; static ll SC[7][7]; static int WD[7][4]; static const char*WN[7];
static void scores(const char*csv){int d[33][3];ll w[33],W=0;FILE*f=fopen(csv,"r");char b[400];if(!fgets(b,400,f))exit(1);
 for(int j=0;j<33;j++){ll s,x[7];if(!fgets(b,400,f)||sscanf(b,"%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld",&s,x,x+1,x+2,x+3,x+4,x+5,x+6)!=8)exit(1);
  for(int i=0;i<3;i++)d[j][i]=x[i];ll k=j+1;w[j]=23*k*std::min(66*(k+2),std::min(55*(k+3),60*(k+1)));W+=w[j];if(w[j]!=x[6]){puts("weight mismatch");exit(1);}}
 if(W!=WW)exit(1);fclose(f);
 static const int P[6][3]={{1,2,3},{1,3,2},{2,1,3},{2,3,1},{3,1,2},{3,2,1}};static char nm[7][5];
 for(int k=0;k<7;k++){for(int q=0;q<4;q++)WD[k][q]=k?P[k-1][q%3]:0;for(int q=0;q<4;q++)nm[k][q]="0DKL"[WD[k][q]];WN[k]=nm[k];}
 for(int a=0;a<7;a++)for(int c=0;c<7;c++){int h[6]={WD[a][2],WD[a][3],WD[c][0],WD[c][1],WD[c][2],WD[c][3]};SC[a][c]=0;
  for(int q=2;q<6;q++)for(int j=0;j<33;j++)if(h[q-d[j][0]]==1&&h[q-d[j][1]]==2&&h[q-d[j][2]]==3)SC[a][c]+=w[j];}}
