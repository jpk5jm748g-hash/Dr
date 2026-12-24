// Items 252, 257, 258, 260 (frontier V) and 262, 264, R37.1 (frontier W): lower bounds over the whole range of the minimum dose.
#include "cov.h"
static ll N,CE;static int DM=9;static bool DEAD=false; struct Env{M5 m;V5 e;ll den;int cand;};
static std::vector<Env> EV,EW; static V5 A5,B5,D5_; static const V5 H{1,1,1,1,1};
static const M5 m1{1,1,1,1,1},m0{0,1,1,1,1};
static double capV(double b){double c=1e9;for(auto&x:{std::make_pair(m1,A5),std::make_pair(m0,B5),std::make_pair(m0,D5_)}){Ref r=ref(x.first,x.second,I::pt(b),I::pt(b));if(r.ok)c=std::min(c,r.hi);}return c;}
static I XS; // first dose of the special path when the second dose is 2
static I F4(I a,I b){St<I> p=init<I>(),n;I h=C<I>(1,2);step<I>(p,a,h,zl(),&n);p=n;step<I>(p,b,h,zl(),&n);p=n;step<I>(p,I(0),I(0),zl(),&n);p=n;return step<I>(p,I(0),I(0),zl(),0);}
static I spec(double e){if(e<=XS.l)return I(2)+XS;double a=0,b=2;for(int k=0;k<60;k++){double c=(a+b)/2;I v=F4(I::pt(e),I::pt(c));if(v.h<0)a=c;else if(v.l>0)b=c;else break;}return I::pt(e)+I(std::max(e,a),std::max(e,b));} // least u1+u2 on mask 11001
static double capW(double b){Ref r=ref(m1,H,I::pt(b),I(0),2);double s=up(spec(b).h+b);return std::min(r.ok?r.hi:1e9,s);}
static std::map<std::pair<Env*,int>,bool> GMc;static ll RN;
static bool cell(std::vector<Env>&E,bool W,double a,double b,int dep){double cp=W?capW(b):capV(b);bool ok=true;ll n0=N;
 for(auto&x:E){Ref r=(x.cand)?ref(x.m,x.e,I(a,b),W?I(0):I(a,b),x.den):ref(x.m,x.e,I::pt(a),I::pt(a),x.den);
  Pro P{x.m,x.e,x.den,{a,a,a,a,a},cp,0};if(W&&!x.cand){for(int t=1;t<5;t++){auto key=std::make_pair(&x,t*1000+(int)floor(a*8));if(!GMc.count(key))GMc[key]=rowmono(x.m,x.e,x.den,t,floor(a*8)/8,4000,&RN);P.gm[t]=GMc[key];}}if(W&&x.cand)P.f[0]=0;if(x.cand||(r.ok&&r.lo>=cp))P.r=&r;
  Rep k=cover(P,20000);N+=k.nodes;if(!k.done){ok=false;if(dep>DM)printf("  mask %d%d%d%d%d env %lld %lld %lld %lld %lld cand %d ref %d sum %.10g cap %.10g nodes %lld\n",x.m[0],x.m[1],x.m[2],x.m[3],x.m[4],x.e[0],x.e[1],x.e[2],x.e[3],x.e[4],x.cand,r.ok,r.lo,cp,k.nodes);break;}}
 if(ok){CE++;return true;}
 if(DEAD)return false;if(dep>DM){DEAD=true;printf("FAILED cell [%.12g,%.12g]\n",a,b);return false;}
 double c=(a+b)/2;bool p=cell(E,W,a,c,dep+1);return cell(E,W,c,b,dep+1)&&p;}
template<class F> static void bis(const char*n,Q a,Q b,F f){ // f certified <0 at a, >0 at b
 int sa=f(a),sb=f(b);if(!(sa<0&&sb>0)){printf("%s: signs %d %d\n",n,sa,sb);return;}for(int i=0;i<110;i++){Q c=(a+b)/2;int s=f(c);if(s<0)a=c;else if(s>0)b=c;else break;}printf("%s in [%s, %s]\n",n,qs(a,22).c_str(),qs(b,22).c_str());}
static int sg(Iv<Q> v){return v.h<0?-1:v.l>0?1:0;}
typedef Iv<Q> J; static J pq(Q x){return J::pt(x);}
static J sum(RefT<Q> r){return J(r.lo,r.hi);}
int main(int c,char**v){scores(v[1]);A5=wsc(PA);B5=wsc(PB);D5_=wsc(PD);
 int ca=0;for(M5 m:{m1,m0}){std::vector<V5> a;paths(m,true,a);a=pareto(a);for(auto&e:a){int k=(m==m1&&e==A5)||(m==m0&&(e==B5||e==D5_));ca+=k;EV.push_back({m,e,WW,k});}printf("mask %d1111: %zu envelopes\n",m[0],a.size());}
 printf("reference paths found among the envelopes: %d of 3\n",ca);
 // thresholds of B: floor eps equals the root at each date
 for(int t=1;t<5;t++){char nm[40];sprintf(nm,"eps_%d (B, year %d)",t+1,2027+t);bis(nm,(Q)0.01,(Q)1.9,[&](Q e){St<J> p=init<J>(),n;for(int j=0;j<t;j++){auto r=refT<Q>(m0,B5,pq(e),pq(e));step<J>(p,r.u[j],C<J>(B5[j],WW),C<J>(19,20),&n);p=n;}return sg(step<J>(p,pq(e),C<J>(B5[t],WW),C<J>(19,20),0));});}
 bis("eps_0 (A = B)",(Q)0.12,(Q)0.14,[&](Q e){return sg(sum(refT<Q>(m1,A5,pq(e),pq(e)))-sum(refT<Q>(m0,B5,pq(e),pq(e))));});
 {auto r=refT<Q>(m0,B5,pq(0.13),pq(0));printf("plateau V = [%s, %s]\n",qs(1+r.lo/2,22).c_str(),qs(1+r.hi/2,22).c_str());}
 N=CE=0;DEAD=false;bool ok=true;double top=1.0875;for(int i=0;i<16;i++)ok&=cell(EV,false,top*i/16,top*(i+1)/16,0);printf("V on (0,%g]: cells %lld nodes %lld closed %d\n",top,CE,N,ok);
 {bool g=true;int n=0;double w;for(double x=1.0685;x<2;x+=w,n++){w=std::min(1./512,(x-1.0684)*.25);Ref r=ref(m0,B5,I(x,x+w),I(0));g&=r.ok&&!r.c[1]&&!r.c[2]&&!r.c[3]&&!r.c[4];}printf("B on [1.0685,2]: all four floors bind on %d cells: %d\n",n,g);}
 {int n=0;bool g=true;double a=0;while(a<1.0635){double b=std::min(1.0635,a+1./512);Ref B=ref(m0,B5,I(a,b),I(0)),D=ref(m0,D5_,I(a,b),I(0));if(D.ok&&!(D.lo>B.hi)){bool fine=false;for(int k=1;k<=64;k++){double x=a+(b-a)*(k-1)/64,y=a+(b-a)*k/64;Ref B1=ref(m0,B5,I(x,y),I(0)),D1=ref(m0,D5_,I(x,y),I(0));fine=!D1.ok||D1.lo>B1.hi;if(!fine)break;}g&=fine;if(!fine)printf("  D vs B open at %g %g: %g %g\n",a,b,D.lo,B.hi);}n++;a=b;}{bool q=true;double mn=9;for(int i=0;i<16;i++){I e(i*.01,(i+1)*.01);Ref A=ref(m1,A5,e,e);D5 HH[5];St<D5> p=init<D5>();for(int t=0;t<5;t++){D5 u(A.u[t]);u.g[t]=I(1);St<D5> k;HH[t]=step<D5>(p,u,D5(C<I>(A5[t],WW)),D5(zl()),&k);p=k;q&=t==0||A.c[t]==1;}I mu[5];for(int k=4;k>=0;k--){I w(1);for(int j=k+1;j<5;j++)w=w-mu[j]*HH[j].g[k]/HH[j].g[j];mu[k]=w;}mn=std::min(mn,mu[0].l);}printf("slope of the cost sum of A on (0,.16]: only the first floor binds %d, slope at least %.4f\n",q,mn);}
  printf("cost of D above cost of B on %d cells: %d\n",n,g);
  g=true;n=0;for(double a=.15;a<1.0;a+=1./1024){double b=a+1./1024;Ref A=ref(m1,A5,I(a,b),I(a,b)),B=ref(m0,B5,I(a,b),I(0));n++;if(A.ok&&!(A.lo>B.hi)&&!(A.c[1]==0&&A.c[2]==0&&A.c[3]==0&&A.c[4]==0&&a>0)){bool q=true;for(int k=0;k<32;k++){I y(a+(b-a)*k/32,a+(b-a)*(k+1)/32);Ref A1=ref(m1,A5,y,y),B1=ref(m0,B5,y,I(0));q&=A1.lo>B1.hi;}if(!q){g=false;printf("  A vs B open at %g\n",a);}}}printf("cost of A above cost of B beyond .15 on %d cells: %d\n",n,g);}
 // ---- best law
 {double a=1.1,b=1.3;for(int k=0;k<60;k++){double q=(a+b)/2;I s=F4(I::pt(q),I(2));if(s.h<0)a=q;else if(s.l>0)b=q;else break;}XS=I(a,b);}
 auto F4q=[&](Q a,Q b){St<J> p=init<J>(),n;J h=C<J>(1,2),z=C<J>(19,20);step<J>(p,pq(a),h,z,&n);p=n;step<J>(p,pq(b),h,z,&n);p=n;step<J>(p,J(0),J(0),z,&n);p=n;return step<J>(p,J(0),J(0),z,0);};
 bis("x_*",(Q)1.1,(Q)1.3,[&](Q a){return sg(F4q(a,2));}); bis("eps_h",(Q)1.3,(Q)1.9,[&](Q a){return sg(F4q(a,a));});
 {std::vector<std::array<double,4>> S{{.5,2,0,2}};ll n=0;bool g=true;while(S.size()){auto b=S.back();S.pop_back();if(++n>200000){g=false;break;}typedef Du<double,4> D;bool good=false;try{ // derivatives of the fourth-year residual in (u1,u2) at score 1/2, and in the two effective inputs
     if(F4(I::pt(b[1]),I::pt(b[3])).h<0&&false)good=true;
     St<D> p=init<D>(),m;D h(C<I>(1,2)),z(zl());D u1(I(b[0],b[1])),u2(I(b[2],b[3]));u1.g[0]=I(1);u2.g[1]=I(1);step<D>(p,u1,h,z,&m);p=m;step<D>(p,u2,h,z,&m);p=m;step<D>(p,D(0),D(0),z,&m);p=m;D G=step<D>(p,D(0),D(0),z,0);
     D v1(I(b[0],b[1])),v2(I(b[2],b[3])),e1(I(0,.5)*v1.v),e2(I(0,.5)*v2.v);e1.g[0]=I(1);e2.g[1]=I(1);p=init<D>();step<D>(p,v1,h,z,&m,0,false,&e1);p=m;step<D>(p,v2,h,z,&m,0,false,&e2);p=m;step<D>(p,D(0),D(0),z,&m);p=m;D G2=step<D>(p,D(0),D(0),z,0);
     good=G.g[0].l>0&&(G.g[1]-G.g[0]).l>0&&G2.g[0].l>=0&&G2.g[1].l>=0;}catch(Bad&){}
   if(good)continue;auto d=b;if(b[1]-b[0]>b[3]-b[2]){b[1]=d[0]=(b[0]+b[1])/2;}else b[3]=d[2]=(b[2]+b[3])/2;if(b[1]-b[0]<1e-5){g=false;printf("  open near %g %g\n",b[0],b[2]);break;}S.push_back(b);S.push_back(d);}
  Pro P{{1,1,0,0,1},{1,1,0,0,1},2,{0,0,0,0,0},10,0};std::vector<Box> K;P.useKeep=true;P.keep=&K;for(int i=0;i<5;i++)P.kl[i]=0,P.kh[i]=2;P.kl[0]=.5;Rep r=cover(P,100000);printf("mask 11001: gradient order on [.5,2]x[0,2] with %lld boxes: %d; first dose below .5 excluded %d (%lld nodes)\n",n,g,r.done,r.nodes);}
 EW.push_back({m1,H,2,1});for(int k=0;k<32;k++){M5 m;int s=0;for(int i=0;i<5;i++)m[i]=k>>i&1,s+=m[i];if(s<3||m==m1||m==m0||m==M5{1,1,0,0,1})continue;V5 e;for(int i=0;i<5;i++)e[i]=m[i];EW.push_back({m,e,2,0});}
 printf("best law: %zu mask problems besides 11001\n",EW.size());
 N=CE=0;DEAD=false;ok=true;double tw=1.6253;for(int i=0;i<26;i++)ok&=cell(EW,true,tw*i/26,tw*(i+1)/26,0);printf("W on (0,%g]: cells %lld nodes %lld closed %d (score-order boxes %lld)\n",tw,CE,N,ok,RN);
 for(int t=1;t<5;t++){char nm[40];sprintf(nm,"floor binds in year %d",2027+t);bis(nm,(Q)0.01,(Q)1.9,[&](Q e){St<J> p=init<J>(),n;auto r=refT<Q>(m0,H,pq(e),J(0),2);for(int j=0;j<t;j++){step<J>(p,r.u[j],j?C<J>(1,2):J(0),C<J>(19,20),&n);p=n;}return sg(step<J>(p,pq(e),C<J>(1,2),C<J>(19,20),0));});}
 auto pre=[&](const char*n,const V5&e,ll den,double a,double b){bool g=true;int k=0;double mn=9;for(double x=a;x<b;x+=1./256,k++){typedef Du<double,1> D;St<D> p=init<D>(),q;for(int t=0;t<5;t++){D u(0);if(t){u=D(I(x,x+1./256));u.g[0]=I(1);}D G=step<D>(p,u,D(C<I>(e[t],den)),D(zl()),&q);p=q;if(t)mn=std::min(mn,G.g[0].l);}}printf("%s: equal-dose growth residuals of years two to five rise on [%g,%g], slope >= %.4f, %d cells\n",n,a,b,mn,k);};
 pre("path B",B5,WW,.39,1.1);pre("four-date path",H,2,.15,.56);
}
