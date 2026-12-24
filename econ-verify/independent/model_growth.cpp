#include "cov.h"
int main(int c,char**v){scores(v[1]);
 {St<I> p=init<I>(),n;double y=1;for(int t=0;t<5;t++){I G=step<I>(p,I(0),I(0),zl(),&n);double g=std::sqrt((G.l+G.h)/2+TG[t]*TG[t]/1e4)-1;printf("no support, year %d: growth %.3f%%, K %.3f -> %.3f\n",t+1,100*g,(p.K.l+p.K.h)/2,(n.K.l+n.K.h)/2);p=n;}}
 for(int k=0;k<2;k++){M5 m=k?M5{0,1,1,1,1}:M5{1,1,1,1,1};V5 e=wsc(k?PB:PA);Ref r=ref(m,e,I(0),I(0));St<I> p=init<I>(),n;double cost=1;for(int t=0;t<5;t++){I s=C<I>(e[t],WW);I G=step<I>(p,r.u[t],s,zl(),&n);double f=(n.r*sqrt(n.rho)/p.r).l;double Q=0;printf("path %c year %d: dose %.4f, growth %.3f%%, productivity %+.2f%%, tax rate %.3f, K %.2f\n","AB"[k],t+1,(r.u[t].l+r.u[t].h)/2,100*(std::sqrt((G.l+G.h)/2+TG[t]*TG[t]/1e4)-1),100*(f-1),.2+.5*(r.u[t].l+r.u[t].h)/2,(n.K.l+n.K.h)/2);p=n;}printf("sum %.4f\n",r.lo);}
}
