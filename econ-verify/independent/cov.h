// Branch and bound for the smallest total dose. A node is a box of doses and scores.
#pragma once
#include "eco.h"
#include <set>
#include <map>
typedef Iv<double> I; typedef std::array<ll,5> V5; typedef std::array<int,5> M5; typedef Du<double,5> D5;
inline I zl(){static I z=C<I>(19,20);return z;}
struct Ref{bool ok;I u[5];int c[5];double lo,hi;}; // c: 0 floor binds, 1 growth binds, 2 undecided
// sequentially smallest doses >= floor F meeting the growth targets at the low shock (scores env/WW)
template<class R> struct RefT{bool ok;Iv<R> u[5];int c[5];R lo,hi;};
template<class R> RefT<R> refT(const M5&m,const V5&env,Iv<R> F,Iv<R> F1,ll den=WW,int it=130){typedef Iv<R> J;RefT<R> r;r.ok=true;St<J> p=init<J>();J z=C<J>(19,20),tot(0);
 for(int t=0;t<5;t++){J s=C<J>(env[t],den),u(0);r.c[t]=0;
  if(m[t]){if(t==0)u=F1;else{auto g=[&](R c){return step<J>(p,J::pt(c),s,z,0);};
    if(g(0).l>=0){u=F;}
    else{R a=0,b=2;if(!(g(b).l>0)){r.ok=false;return r;}R x=0,y=2; // a: certified negative, b: certified positive
     for(int k=0;k<it;k++){R q=(x+y)/2;if(q<=x||q>=y)break;J v=g(q);if(v.h<0)a=x=q;else if(v.l>0)b=y=q;else{R x1=x,y1=y;y1=q;x1=q; // certify each side separately
        for(int i=0;i<it;i++){R h=(x+y1)/2;if(h<=x||h>=y1)break;if(g(h).h<0)x=h;else y1=h;}a=x;
        for(int i=0;i<it;i++){R h=(x1+y)/2;if(h<=x1||h>=y)break;if(g(h).l>0)y=h;else x1=h;}b=y;break;}}
     u=J(std::max(F.l,a),std::max(F.h,b));r.c[t]=a>F.h?1:(b<F.l?0:2);}}}
  else {if(t>0&&step<J>(p,J(0),J(0),z,0).h<0){r.ok=false;}}
  r.u[t]=u;tot=tot+u;St<J> n;step<J>(p,u,m[t]?s:J(0),z,&n);p=n;}
 r.lo=tot.l;r.hi=tot.h;return r;}
inline Ref ref(const M5&m,const V5&e,I F,I F1,ll den=WW){auto r=refT<double>(m,e,F,F1,den,60);Ref q;q.ok=r.ok;q.lo=r.lo;q.hi=r.hi;for(int i=0;i<5;i++)q.u[i]=r.u[i],q.c[i]=r.c[i];return q;}
struct Box{double l[5],h[5];I s[5];};
struct Pro{M5 m;V5 env;ll den;double f[5];double cap;const Ref*r;bool rowany;std::vector<Box>*keep;double kl[5],kh[5];bool useKeep;bool gm[5];}; // gm[t]: row t is known to rise with every score on the whole dose range
struct Rep{ll nodes,rej,dual,kept;bool done;};
inline Rep cover(const Pro&P,ll maxn){Rep q{0,0,0,0,false};std::vector<Box> S;Box b;I E[5];for(int t=0;t<5;t++){E[t]=C<I>(P.env[t],P.den);b.l[t]=P.m[t]?P.f[t]:0;b.h[t]=P.m[t]?2:0;b.s[t]=P.m[t]?I(0,E[t].h):I(0);}
 S.push_back(b);
 while(S.size()){if(q.nodes>=maxn)return q;q.nodes++;b=S.back();S.pop_back();bool out=false;
  for(int pass=0;pass<3&&!out;pass++){I L(0);for(int t=0;t<5;t++)L=L+I::pt(b.l[t]);double ch=0;
   if(L.l>P.cap){out=true;break;}
   for(int t=0;t<5;t++){double o=0;for(int j=0;j<5;j++)if(j!=t)o=dn(o+b.l[j]);double c=up(P.cap-o);if(c<b.h[t]){ch+=b.h[t]-c;b.h[t]=c;}if(b.h[t]<b.l[t]){out=true;break;}}
   if(out)break;
   try{St<I> p=init<I>(),pe=init<I>();for(int t=0;t<5;t++){I s=b.s[t];
     if(t){auto g=[&](double c){return step<I>(P.gm[t]?pe:p,I::pt(c),P.gm[t]&&P.m[t]?E[t]:I::pt(s.h),zl(),0).h<0;};
      if(g(b.h[t])){out=true;break;}
      if(P.m[t]&&b.h[t]>b.l[t]){double x=b.l[t],y=b.h[t];if(g(x)){for(int k=0;k<14;k++){double c=(x+y)/2;if(g(c))x=c;else y=c;}ch+=x-b.l[t];b.l[t]=x;}}}
     St<I> n;step<I>(p,I(b.l[t],b.h[t]),s,zl(),&n);p=n;step<I>(pe,I(b.l[t],b.h[t]),P.m[t]?E[t]:I(0),zl(),&n);pe=n;}}catch(Bad&){}
   if(ch<1e-3)break;}
  if(out){q.rej++;continue;}
  if(P.useKeep){bool in=true;for(int t=0;t<5;t++)in&=b.l[t]>=P.kl[t]&&b.h[t]<=P.kh[t];if(in){q.kept++;if(P.keep)P.keep->push_back(b);continue;}}
  bool acc=false;double sw=0;int sj=-1;
  try{ // derivative tests
   St<D5> p=init<D5>();D5 G[5];for(int t=0;t<5;t++){D5 u(I(b.l[t],b.h[t])),s(I(b.s[t].l,E[t].h));D5 ef(P.m[t]?s.v*u.v:I(0));if(P.m[t])ef.g[t]=I(1);St<D5> n;G[t]=step<D5>(p,u,s,D5(zl()),&n,0,false,&ef);p=n;}
   bool mono[5];for(int t=0;t<5;t++){mono[t]=true;for(int j=0;j<=t;j++)if(!P.gm[t]&&P.m[j]&&!(G[t].g[j].l>=0)){mono[t]=false;double w=b.s[j].w();if(w>sw)sw=w,sj=j;}}
   auto jac=[&](bool hu,D5*H){St<D5> p=init<D5>();for(int t=0;t<5;t++){I v(b.l[t],b.h[t]);if(hu)v=hull(v,P.r->u[t]);D5 u(v);if(P.m[t])u.g[t]=I(1);St<D5> n;H[t]=step<D5>(p,u,D5(P.m[t]?E[t]:I(0)),D5(zl()),&n);p=n;}};
   if(P.r&&P.r->ok){D5 H[5];jac(true,H);I mu[5];acc=true;for(int k=4;k>=0&&acc;k--)if(P.m[k]){I v(1);for(int j=k+1;j<5;j++)if(P.m[j]&&P.r->c[j]){I x=mu[j]*H[j].g[k]/H[j].g[j];if(P.r->c[j]==2)x=hull(x,I(0));v=v-x;}
      if(!(v.l>0))acc=false;if(k>0&&P.r->c[k]&&!mono[k])acc=false;mu[k]=v;}}
   if(!acc){ // linear majorant with the remaining budget
    D5 H[5];jac(false,H);St<I> p=init<I>();I bud=I::pt(P.cap);for(int t=0;t<5;t++)bud=bud-I::pt(b.l[t]);double left=std::max(0.,bud.h);
    for(int t=0;t<5&&!out;t++){St<I> n;I g=step<I>(p,I::pt(b.l[t]),P.m[t]?E[t]:I(0),zl(),&n);p=n;if(t&&mono[t]){std::vector<std::pair<double,double>> a;for(int j=0;j<=t;j++)if(P.m[j])a.push_back({std::max(0.,H[t].g[j].h),up(b.h[j]-b.l[j])});std::sort(a.rbegin(),a.rend());double v=g.h,z=left;for(auto&x:a){double y=std::min(z,x.second);v=up(v+up(x.first*y));z=up(z-y);if(z<=0)break;}if(v<0)out=true;}}}
  }catch(Bad&){acc=false;}
  if(out){q.rej++;continue;} if(acc){q.dual++;continue;}
  int j=0;double w=-1;for(int t=0;t<5;t++)if(b.h[t]-b.l[t]>w)w=b.h[t]-b.l[t],j=t;
  Box c=b; if(sj>=0&&sw>4*w){double x=b.s[sj].mid();b.s[sj].h=x;c.s[sj].l=x;}
  else{double x=(b.l[j]+b.h[j])/2;b.h[j]=x;c.l[j]=x;if(w<1e-12)return q;}
  S.push_back(b);S.push_back(c);}
 q.done=true;return q;}
// does growth row t rise with every effective score, for doses in [f,2] on active dates and scores in [0,env]?
inline bool rowmono(const M5&m,const V5&env,ll den,int t,double f,ll lim,ll*cnt){struct X{double ul[5],uh[5],sl[5],sh[5];};std::vector<X> S;X b;for(int j=0;j<5;j++){b.ul[j]=m[j]?f:0;b.uh[j]=m[j]?2:0;b.sl[j]=0;b.sh[j]=m[j]?C<I>(env[j],den).h:0;}S.push_back(b);
 while(S.size()){if(--lim<0)return false;(*cnt)++;b=S.back();S.pop_back();bool ok=true;try{St<D5> p=init<D5>();D5 G;for(int j=0;j<=t;j++){D5 u(I(b.ul[j],b.uh[j])),ef(I(b.sl[j],b.sh[j])*u.v);if(m[j])ef.g[j]=I(1);else ef=D5(I(0));St<D5> n;G=step<D5>(p,u,D5(I(0)),D5(zl()),&n,0,false,&ef);p=n;}for(int j=0;j<=t;j++)if(m[j])ok&=G.g[j].l>=0;}catch(Bad&){ok=false;}
  if(ok)continue;int k=0;double w=-1;for(int j=0;j<=t;j++){if(b.uh[j]-b.ul[j]>w)w=b.uh[j]-b.ul[j],k=j;if(2*(b.sh[j]-b.sl[j])>w)w=2*(b.sh[j]-b.sl[j]),k=j+5;}X c=b;if(k<5)b.uh[k]=c.ul[k]=(b.ul[k]+b.uh[k])/2;else b.sh[k-5]=c.sl[k-5]=(b.sl[k-5]+b.sh[k-5])/2;S.push_back(b);S.push_back(c);}
 return true;}
inline std::vector<V5> pareto(std::vector<V5> v){std::sort(v.rbegin(),v.rend());v.erase(std::unique(v.begin(),v.end()),v.end());std::vector<V5> o;for(auto&a:v){bool d=false;for(auto&b:o){bool g=true;for(int i=0;i<5;i++)g&=b[i]>=a[i];if(g){d=true;break;}}if(!d)o.push_back(a);}return o;}
// maximal score vectors of a mask; genuine=true uses only non-idle words on active dates
inline void paths(const M5&m,bool genuine,std::vector<V5>&o){int k[5];for(k[0]=0;k[0]<7;k[0]++)for(k[1]=0;k[1]<7;k[1]++)for(k[2]=0;k[2]<7;k[2]++)for(k[3]=0;k[3]<7;k[3]++)for(k[4]=0;k[4]<7;k[4]++){bool ok=true;for(int t=0;t<5;t++)ok&=m[t]?(!genuine||k[t]):!k[t];if(!ok)continue;V5 v;int p=0;for(int t=0;t<5;t++){v[t]=SC[p][k[t]];p=k[t];}o.push_back(v);}}
inline V5 wsc(const char*const w[5]){V5 v;int p=0;for(int t=0;t<5;t++){int k=0;while(std::string(WN[k])!=w[t])k++;v[t]=SC[p][k];p=k;}return v;}
static const char*const PA[5]={"DKLD","KLDK","LDKL","DKLD","KLDK"},*const PB[5]={"0000","KLDK","LDKL","DKLD","KLDK"},*const PD[5]={"0000","DKLD","KLDK","LDKL","DKLD"};
inline std::string qs(Q x,int n=26){char b[80];quadmath_snprintf(b,80,("%."+std::to_string(n)+"Qg").c_str(),x);return b;}
