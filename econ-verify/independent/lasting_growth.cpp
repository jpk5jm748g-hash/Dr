// Twelve percent growth in every year without end, in the funded economy of Chapter 44, for every sequence of shocks in [19/20,21/20].
// Interval arithmetic with outward rounding. usage: lasting_growth sectors.csv
#include "cov.h"
struct S5{I x,B1,B2,r;double K,J,R;I e,d,rho;}; // r=m/sqrt K; K,J,R: lower bounds
static const I ZZ(dn(.95),up(1.05));
struct Out{double g;double mg;double tax;double hi;};
// one year; a: dose, me: enclosure of H+Z, s: score, z: shock
static Out year(const S5&p,double a,I me,I s,I z,S5*n){
 I u=I::pt(a),e=C<I>(967,80)+C<I>(11,32)*u-C<I>(101,400)*(p.B1+p.B2+p.B2),d=C<I>(3,2)-p.x/I(4);
 I jj=I(1)-I(1)/(I(1)+I::pt(p.J));jj.h=1; I f=I(1)+C<I>(3,10)*z*jj*s*u*(I(1)+me/I(8));
 I G=f*f*(e/p.e)*(p.d/d)*p.rho;
 I c1=C<I>(159,20)+C<I>(3,8)*u+C<I>(101,100)*p.B1,c2=C<I>(237,20)-C<I>(7,8)*u+C<I>(101,100)*p.B2,q=e/d;
 I I1=c1+q*p.x,I2=c2+q*(I(1)-p.x),b1=C<I>(3,100)*I1,b2=I2/I(25),tx=C<I>(1,5)+u/I(2),M=C<I>(101,100)*(p.B1+p.B2),gv=tx+b1+b2-M;
 I v1=I1/I(8),v2=I2/I(10),rt=sqrt(d/e),rp=p.r*f,c=(v1+v2)*rt; // rp is increasing in the old r and f
 auto nr=[&](double z,double cc){I Z=I::pt(z);return Z/sqrt(C<I>(3,4)+I::pt(cc)*Z);}; // increasing in Z, decreasing in c
 I w=c*rp,rho=C<I>(3,4)+w,th=w/rho,om=v1/(v1+v2);
 double Qh=(I(2)*q).h; Out o; I tq=tx/(I(2)*q);
 o.mg=std::min({gv.l,(I(32)-I1).l,(I(24)-I2).l,(C<I>(13,50)*(I(2)*q)-b1-b2).l,(I::pt(p.R)*(C<I>(7,5)+u/I(10))-(C<I>(9,4)*(I(2)*q)+tx+M+b1+b2+u/I(2)+C<I>(1,5))).l});
 o.g=sqrt(I(std::max(0.,G.l),G.h)).l;o.hi=sqrt(I(std::max(0.,G.l),G.h)).h;o.tax=tq.h;
 if(n){n->x=p.x+th*(om-p.x);n->x=cap(n->x,hull(p.x,om));n->B1=b1;n->B2=b2;n->r=I(nr(rp.l,c.h).l,nr(rp.h,c.l).h);n->K=dn(p.K*rho.l);
  double ql=(I::pt(p.K)*rt*I(rp.l,rp.l)).l; n->J=(C<I>(4,5)*I::pt(p.J)+gv*I::pt(ql)/I(2)).l;n->R=(C<I>(9,10)*I::pt(p.R)+(v1/I(2)+v2/I(2)+gv/I(4))*I::pt(ql)).l;n->e=e;n->d=d;n->rho=rho;}
 return o;}
static S5 restpoint(){ // floating iteration, then inclusion of the image in a box: a resting state lies inside
 double x=.45,b1=.37,b2=.68,K=28,R=37,J=1,m=1.2;auto it=[&](){double e=967/80.-101/400.*(b1+2*b2),d=1.5-x/4,q=e/d,i1=7.95+1.01*b1+q*x,i2=11.85+1.01*b2+q*(1-x),v1=i1/8,v2=i2/10,G=.2+.03*i1+.04*i2-1.01*(b1+b2),qq=m*sqrt(K*d/e),k=.75*K+(v1+v2)*qq,k1=.75*K*x+v1*qq;R=.9*R+(i1/16+i2/20+G/4)*qq;J=.8*J+G*qq/2;x=k1/k;K=k;b1=.03*i1;b2=.04*i2;};
 for(int i=0;i<20000;i++)it();
 S5 s;double E=1e-7;s.x=I(x-E,x+E);s.B1=I(b1-E,b1+E);s.B2=I(b2-E,b2+E);double r=m/sqrt(K);s.r=I(r-E,r+E);s.K=K*(1-1e-7);s.J=J*(1-1e-6);s.R=R*(1-1e-6);
 s.e=C<I>(967,80)-C<I>(101,400)*(s.B1+s.B2+s.B2);s.d=C<I>(3,2)-s.x/I(4);s.rho=I(1);
 S5 n;Out o=year(s,0,I(0),I(0),I(1),&n);auto in=[](I a,I b){return a.l>=b.l&&a.h<=b.h;};
 printf("resting state: image inside the box %d, K %.4f, margin %.4f, growth of the resting economy in [%.7f,%.7f]\n",in(n.x,s.x)&&in(n.B1,s.B1)&&in(n.B2,s.B2)&&in(n.r,s.r),K,o.mg,o.g-1,o.hi-1);return s;}
static I mem(const std::vector<double>&D){int t=D.size()-1;I hs(0),H(0),Z(0);ll gs=0;for(int i=0;i<=t;i++){hs=hs+C<I>(1,i+1);H=H+I::pt(D[t-i])*C<I>(1,i+1);if(i<5){gs+=GW[i];Z=Z+I::pt(D[t-i])*C<I>(GW[i],1);}}return H/hs+Z/C<I>(gs,1);}
int main(int c,char**v){scores(v[1]);int ix[3];const char*nm[3]={"KLDK","LDKL","DKLD"};for(int j=0;j<3;j++)for(int i=0;i<7;i++)if(!strcmp(WN[i],nm[j]))ix[j]=i;
 double TT[5]={1.04,1.06,1.08,1.10,1.12};
 for(int st=0;st<2;st++){puts(st?"== start of Chapter 44":"== resting economy, full use");S5 s;
  if(!st)s=restpoint();else{s.x=C<I>(201,468);s.B1=s.B2=I(0);s.r=C<I>(6,5)/sqrt(C<I>(117,10));s.K=dn(11.7);s.J=1;s.R=dn(3753/80.);}
  // words: Table 64.1 for the resting start (KLDK,KLDK,LDKL,DKLD,KLDK), Table 46.1 for the other; then the three-quarter cycle
  int w0[2][5]={{0,0,1,2,0},{2,0,1,2,0}};std::vector<double> D;int pr=0;double mn=9,mg=9,tx=0,sum=0;const int N=90;double last[3]={0,0,0};
  for(int t=0;t<N;t++){int w=ix[t<5?w0[st][t]:(t-4)%3];I sc=C<I>(SC[pr][w],WW);double tg=t<5?TT[t]:1.12;
   auto gr=[&](double a){D.push_back(a);Out o;S5 q=s;if(st&&t==0){ // first year against Y=21
      I e=C<I>(967,80)+C<I>(11,32)*I::pt(a),d=C<I>(3,2)-s.x/I(4);I m=C<I>(6,5);I f=I(1)+C<I>(3,10)*ZZ/I(2)*sc*I::pt(a)*(I(1)+mem(D)/I(8));I Y=I(2)*m*f*sqrt(e*C<I>(117,10)/d);q.e=e;q.d=d;q.rho=I(1);o=year(q,a,mem(D),sc,ZZ,0);o.g=(Y/I(21)).l;o.hi=(Y/I(21)).h;}
     else o=year(q,a,mem(D),sc,ZZ,0);D.pop_back();return o;};
   double a=0;if(t>=N-6)a=last[t%3];else if(gr(0).g<tg){int lo=0,hi=2000;if(gr(2).g<tg){printf("not reached in year %d\n",t+1);return 1;}while(hi-lo>1){int k=(lo+hi)/2;if(gr(k/1000.).g<tg)lo=k;else hi=k;}a=hi/1000.;}
   if(t>=N-9&&t<N-6)last[t%3]=a=std::min(2.,a+.03);
   Out o=gr(a);if(o.g<tg||o.mg<0){printf("FAIL year %d growth %.5f margin %.4f\n",t+1,o.g,o.mg);return 1;}
   D.push_back(a);if(st&&t==0){s.e=C<I>(967,80)+C<I>(11,32)*I::pt(a);s.d=C<I>(3,2)-s.x/I(4);s.rho=I(1);}S5 n;year(s,a,mem(D),sc,ZZ,&n);
   if(t<8||t>=N-3)printf("year %2d %s dose %.3f growth in [%.3f,%.3f]%% margin %.3f tax/output<%.4f K>%.4g J>%.4g R>%.4g\n",t+1,WN[w],a,100*(o.g-1),100*(o.hi-1),o.mg,o.tax,s.K,s.J,s.R);
   mn=std::min(mn,o.g);mg=std::min(mg,o.mg);tx=std::max(tx,o.tax);s=n;pr=w;}
  // ---- tail: periodic doses for ever. Three boxes, one per phase, that map into each other; memory between the least dose and the largest
  double a[3];for(int k=0;k<3;k++)a[(N+k)%3]=last[(N+k)%3];double al=std::min({a[0],a[1],a[2]}),ae=al;for(int i=5;i<N;i++)ae=std::min(ae,D[i]);
  // the first five years carry at most 5/86/h(91) < 0.012 of the harmonic weight for ever; all later doses are at least ae
  I me(dn(al+.988*ae),up(2+std::max({a[0],a[1],a[2]})));int p0=N%3;
  // widen the current box until its image after three years lies inside
  S5 b=s;double Kl=s.K,Jl=s.J,Rl=s.R;bool ok=false;auto wd=[](I z,double e){return I(z.l-e,z.h+e);};
  for(int it=0;it<400&&!ok;it++){S5 q=b;int pp=pr;q.K=Kl;q.J=Jl;q.R=Rl;for(int k=0;k<3;k++){int w=ix[(N+k-4)%3];S5 n;year(q,a[(N+k)%3],me,C<I>(SC[pp][w],WW),ZZ,&n);q=n;pp=w;}
   auto in=[](I u,I z){return u.l>=z.l&&u.h<=z.h;};ok=in(q.x,b.x)&&in(q.B1,b.B1)&&in(q.B2,b.B2)&&in(q.r,b.r)&&in(q.e,b.e)&&in(q.d,b.d)&&in(q.rho,b.rho)&&q.K>Kl&&q.J>Jl&&q.R>Rl;
   if(it==399)printf("x%d B%d B%d r%d e%d d%d rho%d K%d J%d R%d\n",in(q.x,b.x),in(q.B1,b.B1),in(q.B2,b.B2),in(q.r,b.r),in(q.e,b.e),in(q.d,b.d),in(q.rho,b.rho),q.K>Kl,q.J>Jl,q.R>Rl);
   if(!ok){auto h=[&](I&z,I y,double e){if(!in(y,z))z=wd(hull(z,y),e);};h(b.x,q.x,1e-6);h(b.B1,q.B1,1e-6);h(b.B2,q.B2,1e-6);h(b.r,q.r,1e-6);h(b.e,q.e,1e-6);h(b.d,q.d,1e-6);h(b.rho,q.rho,1e-6);}}
  double tm=9,tg=9,tt=0;{S5 q=b;int pp=pr;q.K=Kl;q.J=Jl;q.R=Rl;for(int k=0;k<3;k++){int w=ix[(N+k-4)%3];S5 n;Out o=year(q,a[(N+k)%3],me,C<I>(SC[pp][w],WW),ZZ,&n);printf("for ever, phase %s dose %.3f: growth at least %.4f%%, at most %.2f%%, margin %.3f, tax/output<%.4f\n",WN[w],a[(N+k)%3],100*(o.g-1),100*(o.hi-1),o.mg,o.tax);tg=std::min(tg,o.g);tm=std::min(tm,o.mg);tt=std::max(tt,o.tax);q=n;pp=w;}}
  printf("tail box closed %d; from year 6 on growth >= 12%%: %s; least margin %.4f; largest tax share %.4f\n",ok,ok&&tg>=1.12&&tm>0?"PROVED":"OPEN",std::min(mg,tm),std::max(tx,tt));}
}
