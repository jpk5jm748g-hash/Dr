// Global enclosure of the annual optimum of three devices at the corners of an equilateral triangle, all with the same local controller (D,I).
// Outward-rounded interval branch and bound. The threefold symmetry splits the problem into one symmetric and two equal modes.
#include <bits/stdc++.h>
using namespace std; typedef double d; const d E0=2.3e-16;
struct I{d l,h;I(d a=0):l(a),h(a){} I(d a,d b):l(a),h(b){}}; 
static inline d dn(d x){return x-fabs(x)*E0-1e-300;} static inline d upp(d x){return x+fabs(x)*E0+1e-300;}
static inline I operator+(I a,I b){return {dn(a.l+b.l),upp(a.h+b.h)};} static inline I operator-(I a,I b){return {dn(a.l-b.h),upp(a.h-b.l)};} static inline I operator-(I a){return {-a.h,-a.l};}
static inline I operator*(I a,I b){d p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;return {dn(min(min(p,q),min(r,s))),upp(max(max(p,q),max(r,s)))};}
static inline I inv(I a){ if(a.l<=0&&a.h>=0) return {-INFINITY,INFINITY}; return {dn(1/a.h),upp(1/a.l)};}
static inline I sq(I a){d p=a.l*a.l,q=a.h*a.h;return {(a.l<=0&&a.h>=0)?0:max(0.,dn(min(p,q))),upp(max(p,q))};}
static inline I meet(I a,I b){I r(max(a.l,b.l),min(a.h,b.h)); if(r.l>r.h){fprintf(stderr,"empty intersection\n");exit(3);} return r;}
struct Z{I r,i;Z(I a=0,I b=0):r(a),i(b){}}; static inline Z operator+(Z a,Z b){return {a.r+b.r,a.i+b.i};} static inline Z operator-(Z a,Z b){return {a.r-b.r,a.i-b.i};}
static inline Z operator*(Z a,Z b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};} static inline I n2(Z a){return sq(a.r)+sq(a.i);} static inline Z zinv(Z a){I k=inv(n2(a));return {a.r*k,(-a.i)*k};}
static inline I prat(I D,I R,I X){ // D/((D+R)^2+X^2), using the exact maximiser for the upper end when R>=0
 I den=sq(D+R)+sq(X); I r=D*inv(den); if(R.l>=0){ I x2=sq(X); d m2=dn(R.l*R.l)+x2.l; if(m2>0){ d ds=min(max(sqrt(m2),D.l),D.h); // sup over d of d/((d+R.l)^2+x2.l); evaluate at both neighbours of the maximiser
   I a(max(D.l,ds*(1-1e-12)),min(D.h,ds*(1+1e-12))); if(a.l>a.h) a=I(ds,ds); I t=a*inv(sq(a+I(R.l))+I(x2.l)); r.h=min(r.h,t.h);} } return r;}
const int NH=72; const I s3(.57735026918962562,.57735026918962585),s6(.40824829046386296,.40824829046386313),s2(.70710678118654746,.70710678118654769);
struct Fq{ d w; I iw2; d wt[5]; d vlim2; Z Ze[2],gh[2],gs[2]; vector<Z> Fe[3],uh[3],us[3]; }; vector<Fq> fq; d parkw,Yst2,H[5]={.25,1,2,3,4};
struct Q{I r,P;};
static Z sc(Z a,I k){return Z(a.r*k,a.i*k);}
static Q eval(const Fq&f,I D,I X){ const I eta(.88,.88000000000000012); Z z(D,-(I(f.w)*X)),den[2]; I rat[2]; for(int m=0;m<2;m++){ den[m]=zinv(f.Ze[m]+z); rat[m]=prat(D,f.Ze[m].r,f.Ze[m].i-I(f.w)*X); }
 d rl=0,rh=0; auto con=[&](I v2,d lim2){ rl=max(rl,dn(v2.l/lim2)); rh=max(rh,upp(v2.h/lim2)); }; I P(0,0);
 for(int b=0;b<NH;b++){ I pw(0,0); for(int m=0;m<3;m++) pw=pw+n2(f.Fe[m][b])*rat[m>0]; P=P+pw;
  Z v[2],F[2],u[2],s[2]; for(int m=0;m<2;m++){ v[m]=f.Fe[m][b]*den[m]; F[m]=z*v[m]; u[m]=f.uh[m][b]-f.gh[m]*F[m]; s[m]=f.us[m][b]-f.gs[m]*F[m]; }
  auto t=[&](Z*a){return sc(a[0],s3)+sc(a[1],I(2)*s6);}; Z v0=t(v),F0=t(F),u0=t(u),S0=t(s); // device 0; the other devices see the same values at rotated headings
  con(eta*D*n2(v0),250000.); con(n2(v0),f.vlim2); con(n2(F0),1.44e12); con(n2(u0)*f.iw2,1.44); con(n2(S0)*f.iw2,Yst2); }
 return {I(rl,rh),P*I(.5)*inv(I(NH))}; }
static I annual(I D,I X){ I E(0,0); const int nd=3; d park=-500.*nd,cap=(.92*125000-1880)*nd+1e-6;
 for(auto&f:fq){ Q q=eval(f,D,X); for(int j=0;j<5;j++) if(f.wt[j]>0){ I a2=sq(I(H[j]))*I(.125); I r=q.r*a2; I net=I(.8096,.80960000000000011)*a2*q.P-I(1880.*nd); d lo,hi;
   if(r.l>1) lo=hi=park; else { hi=max(park,min(net.h,cap)); lo=r.h<=1?max(park,min(net.l,cap)):park; } E=E+I(lo,hi)*I(f.wt[j]); } }
 return (E+I(park)*I(parkw))*I(.00876,.0087600000000000004); }
int main(int c,char**v){ d tol=atof(v[2]); long lim=atol(v[3]); d Imax=c>4?atof(v[4]):2e6; ifstream in(v[1]); in>>parkw; d M1,m2,K1,K2,Yst; in>>M1>>m2>>K1>>K2>>Yst; Yst2=dn(dn(Yst*Yst));
 for(int t=0;t<7;t++){ Fq f; in>>f.w; for(auto&x:f.wt)in>>x; d M[4][4]; for(auto&r:M)for(auto&x:r)in>>x; vector<Z> F0[2]; for(int b=0;b<NH;b++)for(int j=0;j<2;j++){d a,e;in>>a>>e;F0[j].push_back(Z(a,e));} if(!in){puts("input error");return 2;}
  I w(f.w); f.iw2=inv(sq(w)); f.vlim2=min(2.25,dn(dn(1.44*f.w*f.w)));
  for(int m=0;m<2;m++){ I k(m?-1.:2.); Z S[2][2]; for(int i=0;i<2;i++)for(int j=0;j<2;j++){ I a=I(M[0][2*i+j])+k*I(M[1][2*i+j]),b=I(M[2][2*i+j])+k*I(M[3][2*i+j]); if(i==j)a=a+I(i?m2:M1); I x=w*a; if(i==j)x=x-I(i?K2:K1)*inv(w); S[i][j]=Z(b,-x); }
   Z id=zinv(S[0][0]*S[1][1]-S[0][1]*S[1][0]); Z g[2][2]={{S[1][1]*id,Z()-S[0][1]*id},{Z()-S[1][0]*id,S[0][0]*id}}; Z Y=g[0][0]-g[0][1]-g[1][0]+g[1][1]; f.Ze[m]=zinv(Y); f.gh[m]=g[0][0]-g[0][1]; f.gs[m]=g[1][0]-g[1][1];
   for(int n=m;n<=(m?2:0);n++) for(int b=0;b<NH;b++){ Z q[2]; for(int j=0;j<2;j++){ Z a=F0[j][b],e=F0[j][(b+48)%72],o=F0[j][(b+24)%72]; q[j]=n==0?sc(a+e+o,s3):n==1?sc(sc(a,I(2))-e-o,s6):sc(e-o,s2); }
     Z uu=g[0][0]*q[0]+g[0][1]*q[1],ss=g[1][0]*q[0]+g[1][1]*q[1]; f.uh[n].push_back(uu);f.us[n].push_back(ss);f.Fe[n].push_back(f.Ze[m]*(uu-ss)); } }
  fq.push_back(f); }
 struct Node{d hi;I D,X;bool operator<(const Node&o)const{return hi<o.hi;}}; priority_queue<Node> pq; I D0(5e4,1e6),X0(0,Imax); pq.push({annual(D0,X0).h,D0,X0}); d best=-1e9,bD=0,bX=0; long it=0;
 auto tr=[&](d D,d X){D=round(D);X=round(X);d l=annual(I(D),I(X)).l;if(l>best){best=l;bD=D;bX=X;}}; for(int i=0;i<=60;i++)for(int j=0;j<=60;j++)tr(5e4+95e4*i/60,Imax*j/60);
 mt19937_64 rg(1);normal_distribution<d> N(0,1); for(int k=0;k<20000;k++){d s=pow(10,-1-4.*k/20000);tr(min(1e6,max(5e4,bD+95e4*s*N(rg))),min(Imax,max(0.,bX+Imax*s*N(rg))));}
 while(!pq.empty()&&pq.top().hi>best+tol&&it<lim){ Node a=pq.top();pq.pop(); bool k=Imax>0&&(a.X.h-a.X.l)/Imax>(a.D.h-a.D.l)/95e4; for(int h=0;h<2;h++){ Node b=a; I&q=k?b.X:b.D; d m=(q.l+q.h)/2; q=h?I(m,q.h):I(q.l,m); b.hi=min(a.hi,annual(b.D,b.X).h); if((it&7)==0)tr((b.D.l+b.D.h)/2,(b.X.l+b.X.h)/2); if(b.hi>best)pq.push(b);} it++; }
 d up=pq.empty()?best:max(best,pq.top().hi); printf("RESULT %s Imax %.0f lower %.6f upper %.6f splits %ld design %.0f %.0f\n",v[1],Imax,best,up,it,bD,bX); for(auto&f:fq){Q q=eval(f,I(bD),I(bX));printf("  w %.6f ratio %.6f mean power %.3f\n",f.w,q.r.h,q.P.h);} }
