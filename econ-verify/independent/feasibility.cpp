// Witness paths: every condition for every shock in [19/20,21/20]^5, then every later year without support.
#include "cov.h"
typedef std::vector<St<I>> VS;
static int CHK=1; // years whose growth at the low shock must be verified on the cell itself (bit t); the others hold by definition of the root
static ll BX; static double ML; static int YR;
// states allowed after 2031: x in [.39,.55], B1 in [.32,.43], B2 in [.59,.745], K>=15, R>=35, m>=1.3
static bool inreg(const St<I>&s){I m=s.r*sqrt(s.K);return s.x.l>=.39&&s.x.h<=.55&&s.B1.l>=.32&&s.B1.h<=.43&&s.B2.l>=.59&&s.B2.h<=.745&&s.K.l>=15&&s.Rr.l>=35&&m.l>=1.3&&s.J.l>0;}
static bool region(){bool ok=true;double ml=1e9;I f1=C<I>(1),lam(0);double k=1e9,gK=1e9,gR=1e9;
 for(int i=0;i<16;i++){I x(dn(.39+.01*i),up(.39+.01*(i+1)));if(i==0)x.l=.39;if(i==15)x.h=.55;
  St<I> s=init<I>();s.t=9;s.K=I(15);s.r=C<I>(13,10)/sqrt(s.K);s.x=x;s.B1=I(.32,.43);s.B2=I(.59,.745);s.Rr=I(30);s.J=I(0);St<I> n;Mg<I> g;step<I>(s,I(0),I(0),I(0),&n,&g,true); // no margin below depends on K, m or J except K itself
  ok&=n.B1.l>=.32&&n.B1.h<=.43&&n.B2.l>=.59&&n.B2.h<=.745&&n.x.l>=.39&&n.x.h<=.55;for(I*q=&g.gov;q<=&g.settle;q++){ok&=q->l>0;ml=std::min(ml,q->l);}
  // investment share itself must lie in the x range
  I a=n.e/n.d,I1=C<I>(159,20)+C<I>(101,100)*s.B1+a*x,I2=C<I>(237,20)+C<I>(101,100)*s.B2+a*(I(1)-x),v1=I1/I(8),v2=I2/I(10),w=v1/(v1+v2);ok&=w.l>=.39&&w.h<=.55;
  I rt=sqrt(n.d/n.e);gK=std::min(gK,(C<I>(13,10)*(v1+v2)*rt).l);gR=std::min(gR,(C<I>(13,10)*(I1/I(16)+I2/I(20)+g.gov/I(4))*rt).l);}
 // K' >= .75K + gK sqrt K, R' >= .9R + gR sqrt K
 double K=15,R=35,mR=35;int t=0;for(;t<200;t++){double K2=dn(dn(.75*K)+dn(gK*dn(sqrt(K)))),R2=dn(dn(.9*R)+dn(gR*dn(sqrt(K))));mR=std::min(mR,R2);if(K2>=K&&R2>=R&&t>0){break;}K=K2;R=R2;}
 ok&=mR>30&&t<200;printf("region: sixteen cells hold %d, least margin %.4f, growth coefficients %.4f %.4f, reserve floor %.3f, monotone after %d years\n",ok,ml,gK,gR,mR,t);return ok;}
static bool enter(VS v){ // idle years from an enclosure of the terminal state
 for(auto&s:v){int k=0;for(;k<30;k++){if(inreg(s))break;St<I> n;Mg<I> g;step<I>(s,I(0),I(0),I(0),&n,&g,true);double q=mlow(g);if(q<0)return false;ML=std::min(ML,q);s=n;}if(k==30)return false;YR=std::max(YR,k);}return true;}
typedef Du<double,5> D;
// low: growth residuals are known to be >=0 at the all-low shock
static bool feas(const M5&m,const I*u,const V5&e,ll den,bool low,int dep=0,I*zz=0){I zd[5];if(!zz){for(int i=0;i<5;i++)zd[i]=I(C<I>(19,20).l,C<I>(21,20).h);zz=zd;}BX++;bool ok=true;int bad=-1;
 try{St<D> p=init<D>(),n;St<I> q=init<I>(),r;for(int t=0;t<5;t++){I s=m[t]?C<I>(e[t],den):I(0);D ef(zz[t]*s*u[t]);if(m[t])ef.g[t]=I(1);D G=step<D>(p,D(u[t]),D(0),D(1),&n,0,false,&ef);p=n;Mg<I> g;I g0=step<I>(q,u[t],s,zz[t],&r,&g);q=r;
   if(g0.l<0){bool d=low;for(int j=0;j<=t;j++)d&=G.g[j].l>=0;if(!d)ok=false;}else ML=std::min(ML,1e9);
   double k=mlow(g);if(k<0)ok=false;else ML=std::min(ML,k);}
  if(ok)ok=enter({q});}catch(Bad&){ok=false;}
 if(ok)return true;if(dep>=8)return false;int j=0;double w=-1;for(int i=0;i<5;i++){double a=zz[i].w()*(m[i]?u[i].h:0);if(a>w)w=a,j=i;}
 I a[5],b[5];for(int i=0;i<5;i++)a[i]=b[i]=zz[i];a[j].h=b[j].l=zz[j].mid();return feas(m,u,e,den,low,dep+1,a)&&feas(m,u,e,den,low,dep+1,b);}
static bool lowrows(const M5&m,const I*u,const V5&e,ll den){try{St<I> p=init<I>(),n;for(int t=0;t<5;t++){I G=step<I>(p,u[t],m[t]?C<I>(e[t],den):I(0),zl(),&n);p=n;if((CHK>>t&1)&&!(G.l>=0))return false;}return true;}catch(Bad&){return false;}}
typedef bool(*Mk)(I,I*); // builds the doses for a cell of floors
static void fam(const char*n,double a,double b,double w0,const M5&m,const V5&e,ll den,Mk mk){BX=0;ML=1e9;YR=0;ll c=0;bool ok=true;std::vector<std::pair<double,double>> S;for(double x=a;x<b;x+=w0)S.push_back({x,std::min(b,x+w0)});
 while(S.size()){auto k=S.back();S.pop_back();I u[5];c++;if(mk(I(k.first,k.second),u)&&lowrows(m,u,e,den)&&feas(m,u,e,den,true))continue;if(k.second-k.first<1e-6){ok=false;printf("  open at %.9g\n",k.first);break;}double h=(k.first+k.second)/2;S.push_back({k.first,h});S.push_back({h,k.second});}
 printf("%-34s floors [%g,%g]: all shocks and all later years %s; cells %lld, shock boxes %lld, idle years to the region <= %d, least margin %.4f\n",n,a,b,ok?"hold":"OPEN",c,BX,YR,ML);}
static V5 A5,B5; static const V5 H{1,1,1,1,1}; static const M5 m1{1,1,1,1,1},m0{0,1,1,1,1},ms{1,1,0,0,1},mt{0,1,1,1,0};
static bool cp(Ref r,I*u){if(!r.ok)return false;for(int i=0;i<5;i++)u[i]=r.u[i];return true;}
int main(int c,char**v){scores(v[1]);A5=wsc(PA);B5=wsc(PB);if(!region())return 1;
 auto one=[&](const char*n,M5 m,V5 e,ll den,std::array<ll,5> d,ll dd){I u[5];ll s=0;for(int i=0;i<5;i++)u[i]=C<I>(d[i],dd),s+=d[i];BX=0;ML=1e9;YR=0;
   // growth at the all-low shock must hold strictly
   bool g=true;St<I> p=init<I>(),q;printf("%s: cost %lld/%lld, growth at the low shock",n,2*dd+s,2*dd);for(int t=0;t<5;t++){I x=step<I>(p,u[t],m[t]?C<I>(e[t],den):I(0),zl(),&q);p=q;g&=x.l>=0;printf(" %.4f%%",100*(sqrt(x.l+TG[t]*TG[t]*1e-4)-1));}bool f=g&&feas(m,u,e,den,g);printf("; all shocks and all later years %s (boxes %lld, idle years %d, least margin %.5f)\n",f?"hold":"OPEN",BX,YR,ML);};
 one("228/231 rational schedule",m1,A5,WW,{1,303,561,905,1224},1000);
 one("246 extra centre",m0,H,2,{0,18,25,45,65},100);
 // 251: score 1/delta at the extra centre, dose = effective input times delta, delta in (0,.001]
 {BX=0;ML=1e9;YR=0;const ll q[5]={0,126,132,287,424};D5 z;bool ok=true;St<D> p=init<D>(),n;St<I> a=init<I>(),b;I dl(0,.001),zz(C<I>(19,20).l,C<I>(21,20).h);double g9=9;for(int t=0;t<5;t++){I Q0=C<I>(q[t],1000),u=Q0*dl,ef=zz*Q0,el=zl()*Q0;Mg<I> g;I G=step<I>(a,u,I(0),I(1),&b,&g,false,&ef);a=b;double k=mlow(g);ok&=G.l>0&&k>=0;ML=std::min(ML,k);g9=std::min(g9,G.l);}ok=ok&&enter({a});printf("251 unbounded law, effective inputs (0,.126,.132,.287,.424), every delta<=1/1000 at once: squared growth margin >= %.4f, all shocks and later years %s (idle years %d)\n",g9,ok?"hold":"OPEN",YR);
  St<I> s=init<I>(),r;step<I>(s,I(0),I(0),zl(),&r);I g=step<I>(r,I(0),I(0),zl(),0);printf("    zero doses: second-year squared growth residual %.6f (<0, so cost 1 is not attained)\n",g.h);}
 // 221: the four discrete paths
 {const char*o[5]={"0000","KLDK","LDKL","DKLD","KLDK"};V5 e=wsc(o);for(auto d:{std::array<int,6>{0,1,1,1,2,19},{0,1,1,1,2,21},{0,1,1,1,1,21}}){St<I> p=init<I>(),q;Mg<I> g;bool ok=true;ML=1e9;YR=0;for(int t=0;t<5;t++){I x=step<I>(p,I(d[t]),t?C<I>(e[t],WW):I(0),C<I>(d[5],20),&q,&g);p=q;ok&=x.l>=0&&mlow(g)>=0;}ok=ok&&enter({p});printf("221 doses (0,1,1,1,%d) productivity %d/20: five years and all later years %s, idle years %d\n",d[4],d[5],ok?"hold":"OPEN",YR);}}
 auto z=[&](const char*n,M5 m,V5 e,ll den,I F1){Ref r=ref(m,e,I(0),F1,den);BX=0;ML=1e9;YR=0;I u[5];cp(r,u);bool f=feas(m,u,e,den,true);printf("%s: all shocks and all later years %s (boxes %lld, idle years %d, least margin %.4f)\n",n,f?"hold":"OPEN",BX,YR,ML);};
 z("241 base optimum",m1,A5,WW,I(0)); z("248 full-cube optimum",m0,H,2,I(0));
 fam("252/257 path A",0,.1291,1./256,m1,A5,WW,[](I f,I*u){return cp(ref(m1,A5,f,f),u);});
 fam("257 path B",.129,2,1./128,m0,B5,WW,[](I f,I*u){return cp(ref(m0,B5,f,I(0)),u);});
 fam("262/R37.1 four-date path",0,1.064,1./128,m0,H,2,[](I f,I*u){return cp(ref(m0,H,f,I(0),2),u);});
 CHK=1|2|4|16;
 fam("R37.1 three-date path (x*,2,0,0,e)",1.0639,1.192,1./128,ms,V5{1,1,0,0,1},2,[](I f,I*u){u[0]=I(1.191800635749816,1.191800635749817);u[0]=I(std::max(f.l,u[0].l),std::max(f.h,u[0].h));u[1]=I(2);if(f.h>1.1918006357498)u[1]=I(1.9995,2);u[2]=u[3]=I(0);u[4]=f;return true;});
 fam("R37.1 three-date path (e,y,0,0,e)",1.1918006357498,1.9,1./256,ms,V5{1,1,0,0,1},2,[](I f,I*u){ // y: clipped root of the fourth-year residual, enclosed from the cell ends
   auto F=[&](I a,double b){St<I> p=init<I>(),n;I h=C<I>(1,2);step<I>(p,a,h,zl(),&n);p=n;step<I>(p,I::pt(b),h,zl(),&n);p=n;step<I>(p,I(0),I(0),zl(),&n);p=n;return step<I>(p,I(0),I(0),zl(),0);};
   double a=0,b=2;{double y=2;for(int k=0;k<50;k++){double q=(a+y)/2;if(F(I::pt(f.h),q).h<0)a=q;else y=q;}}{double x=0;for(int k=0;k<50;k++){double q=(x+b)/2;if(F(I::pt(f.l),q).l>0)b=q;else x=q;}}
   u[0]=f;u[1]=I(std::max(f.l,a),std::max(f.h,b));u[2]=u[3]=I(0);u[4]=f;return true;});
 CHK=31;
 fam("264 path (0,e,e,e,0)",1.9,2,1./64,mt,V5{0,1,1,1,0},2,[](I f,I*u){u[0]=u[4]=I(0);u[1]=u[2]=u[3]=f;return true;});
}
