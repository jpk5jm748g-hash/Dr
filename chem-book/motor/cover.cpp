// interval port of the box cover; every quantity is an outward enclosure, decisions use the safe endpoint
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#pragma STDC FENV_ACCESS ON
using namespace std;
struct I{double n,h;I(double a=0):n(-a),h(a){}I(double l,double u):n(-l),h(u){}double lo()const{return -n;}};
static inline I operator+(I a,I b){I r;r.n=a.n+b.n;r.h=a.h+b.h;return r;}
static inline I operator-(I a){I r;r.n=a.h;r.h=a.n;return r;}
static inline I operator-(I a,I b){return a+(-b);}
static inline I operator*(I a,I b){double al=-a.n,bl=-b.n;I r;r.h=max(max(al*bl,al*b.h),max(a.h*bl,a.h*b.h));r.n=max(max(a.n*bl,a.n*b.h),max((-a.h)*bl,(-a.h)*b.h));return r;}
static inline I inv(I b){if(b.lo()<=0)throw 1;I r;r.h=1/b.lo();r.n=(-1)/b.h;return r;}
static inline I operator/(I a,I b){return a*inv(b);}
static I iexp(I x){ // x<=0, |x|<=16 : (exp(x/64))^64
  x=x*I(1./64);I s(1),t(1);for(int k=1;k<=16;k++){t=t*x/I(k);s=s+t;}double m=max(t.n,t.h);s=s+I(-m,m);for(int i=0;i<6;i++)s=s*s;return s;}
static inline I pos(I a){return I(max(0.,a.lo()),max(0.,a.h));}
int N;I S,b,D,Eb;
struct Bin{I y0,y1,M;int id;}; // M: only lower endpoint is a valid mass; use M.lo()
double tgt;
static double massf(I H){return max(0.,(iexp(-(b*I(H.h)))-Eb).lo());}
struct B{double f0,f1,t0,t1,a0,a1;int d;};
int main(int c,char**v){N=atoi(v[2]);fesetround(FE_UPWARD);I T=I(atof(v[1]));{/*target as decimal*/T=I(atof(v[1]));}tgt=T.lo();
 S=I(16)/I(3);b=I(40)/I(3);D=I(1)/I(10);Eb=iexp(-b);double Sh=S.h;
 int sh=c>3?atoi(v[3]):0,ns=c>4?atoi(v[4]):1;vector<B>st;
 // root cover: 32 x 16 x 16 cells with shared endpoints, cell number mod ns selects the shard
 {auto e=[&](int k){return k==16?Sh:Sh*(k/16.);};int id=0;for(int i=0;i<32;i++)for(int j=0;j<16;j++)for(int k=0;k<16;k++,id++)if((id*2654435761u>>8)%ns==(unsigned)sh)st.push_back({i/16.,(i+1)/16.,e(j),e(j+1),e(k),e(k+1),0});}
 long cells=st.size();long cnt[6]={0};long split=0;int dep=0;vector<Bin>bn;
 while(!st.empty()){B q=st.back();st.pop_back();dep=max(dep,q.d);
  I g0=I(2)-I(q.f1),g1=I(2)-I(q.f0);if(q.t0>q.a1){cnt[0]++;continue;}
  I R1=g1+I(min(q.t1,q.a1));if(R1.h<=2){cnt[1]++;continue;}
  I fac=I(q.f1)*(I(1)-I(2)/R1);if((fac*g1).h<=tgt){cnt[1]++;continue;}
  double a0=max(q.a0,q.t0),delta=0;bool done=false;I den;double eh=0;
  for(int it=0;it<=4;it++){bn.clear();I e(0),J(0),w(0);
   for(int hf=0;hf<2;hf++){double lo=hf?0:-delta,hi=hf?q.t0:0;if(lo==hi)continue;I dy=(I(hi)-I(lo))/I(N);
    for(int i=0;i<N;i++){I y0=I(lo)+I(i)*dy,y1=I(lo)+I(i+1)*dy;if((g0+y0).lo()<=0)continue;
     double u0=max(0.,(I(a0)-y1).lo()),u1=min(Sh,(I(q.a1)-y0).h);if(u0>=S.lo()||u1<=0||u0>u1)continue;
     // min over u in [u0,u1] of 1/u+1/(S-u)=S/(u(S-u)); maximize u(S-u)
     I pr;double hs=(S*I(.5)).h;if(u1<(S*I(.5)).lo())pr=I(u1)*(S-I(u1));else if(u0>hs)pr=I(u0)*(S-I(u0));else pr=S*S*I(.25);
     if(pr.h<=0)continue;I M=I(((D*dy)*S/I(max(1e-300,pr.lo()),pr.h)).lo());if(M.h<=0)continue;bn.push_back({y0,y1,M,hf?i:-1});
     e=e+M;J=J+M/((g1+y0)*(g1+y1));w=w+M*(inv(g0+y0)+inv(g0+y1))*I(.5);}}
   if(e.lo()>g1.h){cnt[2]++;done=true;break;}
   I rem=pos(I(1)-I(w.h));I ge=g1-e;double dl=max(inv(g1).lo(),(J+(e.h<g1.lo()?rem*rem/ge:I(0))).lo());den=I(dl);
   if(fac.h<=(I(tgt)*den).lo()){cnt[3]++;done=true;break;}
   if(it==4||w.h>=1)break;
   double nw=max(delta,min((g0*I(99)/I(100)).lo(),(g0-ge/(I(1)-I(w.h))).lo()));if(nw==delta)break;delta=nw;}
  if(done)continue;
  double corr=0;I cor(0);bool ex=false;if(q.t0>0)for(int j=0;j<N;j++){I y=I(q.t0)*I(j)/I(N),yh=I(q.t0)*I(j+1)/I(N);I cc(0);
    for(auto&z:bn){if(z.id<j)cc=cc+z.M;else cc=cc+z.M*pos(z.y0-y)/(g1+z.y0);}
    if(cc.lo()>g1.h){ex=true;break;}I H=(g1-I(cc.lo()))/(g1+y);double hh=min(1.,max(0.,H.h));cor=cor+I(max(0.,((yh-y)*I(massf(I(hh)))/((g1+y)*(g1+yh))).lo()));}
  if(ex){cnt[2]++;continue;}
  I fin=I(q.f1)*pos(I(1)-I(2)/R1-I(2)*I(cor.lo()));if(fin.h<=(I(tgt)*den).lo()){cnt[4]++;continue;}
  if(q.d>=60||split>2000000000L){printf("FAIL %g %g %g %g %g %g d%d\n",q.f0,q.f1,q.t0,q.t1,q.a0,q.a1,q.d);return 1;}
  split++;double s0=(q.f1-q.f0)/2,s1=(q.t1-q.t0)/Sh,s2=(q.a1-q.a0)/Sh;B p=q;p.d=++q.d;
  if(s0>=s1&&s0>=s2){double m=.5*(q.f0+q.f1);q.f1=m;p.f0=m;}else if(s1>=s2){double m=.5*(q.t0+q.t1);q.t1=m;p.t0=m;}else{double m=.5*(q.a0+q.a1);q.a1=m;p.a0=m;}
  st.push_back(q);st.push_back(p);}
 printf("shard %d/%d cells %ld target %s N %d leaves %ld depth %d span %ld elem %ld mean %ld jensen %ld conc %ld\n",sh,ns,cells,v[1],N,split+cells,dep,cnt[0],cnt[1],cnt[2],cnt[3],cnt[4]);}
