// Tests of the tools themselves: enclosures against quadruple precision, derivatives against differences, model values for comparison.
#include "eco.h"
#include <random>
typedef Iv<double> I; typedef Du<double,5> D;
int main(int c,char**v){scores(v[1]);std::mt19937_64 g(11);std::uniform_real_distribution<double> U(-3,3),P(.01,3);ll n=0,bad=0;
 for(int k=0;k<3000000;k++){double a=U(g),b=U(g),x=P(g),y=P(g);I A(std::min(a,b),std::max(a,b)),X(std::min(x,y),std::max(x,y));double s=U(g),r=P(g);I B(std::min(s,s+.5*r),s+.5*r);double e=P(g)/3;if(e>1)e=1;Q p=(Q)A.l+(Q)e*(A.h-(Q)A.l),q=(Q)X.l+(Q)e*(X.h-(Q)X.l),w=(Q)B.h-(Q)e*(B.h-(Q)B.l);
  auto in=[&](I z,Q t){n++;if(!(z.l<=t&&t<=z.h))bad++;};in(A+B,p+w);in(A-B,p-w);in(A*B,p*w);in(A/X,p/q);in(sqrt(X),sqrtq(q));}
 printf("enclosure tests %lld, failures %lld\n",n,bad);
 ll m=0,bd=0;for(int k=0;k<20000;k++){double u[5],s[5],z[5];for(int i=0;i<5;i++){u[i]=2*P(g)/3;s[i]=P(g)/6;z[i]=.95+.1*P(g)/3;}int j=k%5;double h=1e-6;auto f=[&](double d,Q*o){St<Iv<Q>> p=init<Iv<Q>>(),q;for(int t=0;t<5;t++){o[t]=step<Iv<Q>>(p,Iv<Q>::pt((Q)u[t]+(t==j?(Q)d:0)),Iv<Q>::pt(s[t]),Iv<Q>::pt(z[t]),&q).mid();p=q;}};Q a[5],b[5];f(h,a);f(-h,b);St<D> p=init<D>(),q;for(int t=0;t<5;t++){D x(I::pt(u[t]));if(t==j)x.g[j]=I(1);D G=step<D>(p,x,D(I::pt(s[t])),D(I::pt(z[t])),&q);p=q;double d=(double)((a[t]-b[t])/(2*(Q)h));m++;if(d<G.g[j].l-1e-8||d>G.g[j].h+1e-8)bd++;}}
 printf("derivative tests %lld, failures %lld\n",m,bd);
 FILE*o=fopen("model_points.csv","w");for(int k=0;k<500;k++){double u[5],s[5],z[5];for(int i=0;i<5;i++){u[i]=2*P(g)/3;s[i]=P(g)/6;z[i]=.95+.1*P(g)/3;}St<I> p=init<I>(),q;for(int i=0;i<5;i++)fprintf(o,"%.17g,%.17g,%.17g,",u[i],s[i],z[i]);Mg<I> a;for(int t=0;t<5;t++){I G=step<I>(p,I::pt(u[t]),I::pt(s[t]),I::pt(z[t]),&q,&a);p=q;fprintf(o,"%.15g%c",sqrt(G.mid()+TG[t]*TG[t]*1e-4)-1,',');}fprintf(o,"%.15g\n",a.settle.mid());}fclose(o);return bad||bd;}
