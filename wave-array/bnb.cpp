// Global enclosure of the annual optimum of a two-device array by branch and bound in outward-rounded intervals.
// family 1: one device (D,I); 2: equal local controllers (D,I); 3: independent local controllers (D1,I1,D2,I2); 4: independent even/odd controllers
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
int fam; int nb,np,NH; const I rs2(.70710678118654746,.70710678118654769);
struct Fq{ d w; I iw2; vector<Z> Fe[2]; Z Ze[2]; Z Y4[2][2]; vector<Z> q[2]; vector<Z> uh[2],us[2]; Z gh[2][2],gs[2][2]; d wt[5]; d vlim2; };  // uh[p][b]: zero-port motion, gh[p][q]: response of hull p to port force q
vector<Fq> fq; vector<d> wh; d parkw; d H[5]={.25,1,2,3,4}; d Yst2; 
struct Q{ // normalised by wave amplitude: enclosures of the largest squared constraint ratios over headings and of mean mechanical power
 I r; I P; I Pc; I g[4]; };
static inline I prat(I D,I R,I X){ // D/((D+R)^2+X^2), using the exact maximiser for the upper end when R>=0
 I den=sq(D+R)+sq(X); I r=D*inv(den); if(R.l>=0){ I x2=sq(X); d m2=dn(R.l*R.l)+x2.l; if(m2>0){ d ds=min(max(sqrt(m2),D.l),D.h); // sup over d of d/((d+R.l)^2+x2.l); evaluate at both neighbours of the maximiser
   I a(max(D.l,ds*(1-1e-12)),min(D.h,ds*(1+1e-12))); if(a.l>a.h) a=I(ds,ds); I t=a*inv(sq(a+I(R.l))+I(x2.l)); r.h=min(r.h,t.h);} } return r;}
static Q eval(const Fq&f,const I*x,bool lin=false){ int np_=fam==1?1:2; I D[2],X[2]; if(fam<=2){D[0]=D[1]=x[0];X[0]=X[1]=x[1];} else {D[0]=x[0];X[0]=x[1];D[1]=x[2];X[1]=x[3];} Z z[2]; for(int p=0;p<2;p++) z[p]=Z(D[p],-(I(f.w)*X[p]));
 I Rm(0,0),P(0,0); const I eta(.88,.88000000000000012); d vl=f.vlim2,fl=1.44e12; bool modal=fam==2||fam==4; Z den[2]; I rat[2]; Z M[2][2]; I sc=I(1)*inv(I(8));
 if(fam!=3) for(int m=0;m<np_;m++){ den[m]=zinv(f.Ze[m]+z[m]); rat[m]=prat(D[m],f.Ze[m].r,f.Ze[m].i-I(f.w)*X[m]); }
 else { Z a=f.Y4[0][0]+z[0],b=f.Y4[0][1],c=f.Y4[1][0],e=f.Y4[1][1]+z[1]; // two eliminations of the 2x2 system, intersected below
   Z id=zinv(a*e-b*c); M[0][0]=e*id; M[0][1]=Z()-b*id; M[1][0]=Z()-c*id; M[1][1]=a*id; Z s0=zinv(a-b*c*zinv(e)),s1=zinv(e-b*c*zinv(a)); auto mt=[](Z u,Z v){return Z(meet(u.r,v.r),meet(u.i,v.i));}; if(isfinite(s0.r.l+s0.r.h+s0.i.l+s0.i.h)) M[0][0]=mt(M[0][0],s0); if(isfinite(s1.r.l+s1.r.h+s1.i.l+s1.i.h)) M[1][1]=mt(M[1][1],s1); }
 Z zc[2],Mc[2][2]; I xc[4]; I g[4]={I(0,0),I(0,0),I(0,0),I(0,0)},Pc(0,0); if(lin){ for(int k=0;k<4;k++) xc[k]=I((x[k].l+x[k].h)/2); for(int p=0;p<2;p++) zc[p]=Z(xc[2*p],-(I(f.w)*xc[2*p+1])); Z a=f.Y4[0][0]+zc[0],b=f.Y4[0][1],c=f.Y4[1][0],e=f.Y4[1][1]+zc[1],id=zinv(a*e-b*c); Mc[0][0]=e*id;Mc[0][1]=Z()-b*id;Mc[1][0]=Z()-c*id;Mc[1][1]=a*id; }
 d rl=0,rh=0; auto con=[&](I v2,d lim2){ d a=dn(v2.l/lim2),b=upp(v2.h/lim2); rl=max(rl,a); rh=max(rh,b); };
 for(int b=0;b<NH;b++){ Z v[2],u[2],s[2],F[2]; I pw(0,0);
  if(fam!=3){ Z vm[2]; for(int m=0;m<np_;m++){ vm[m]=f.Fe[m][b]*den[m]; pw=pw+n2(f.Fe[m][b])*rat[m]; }
    if(fam==1){ v[0]=vm[0]; F[0]=z[0]*v[0]; u[0]=f.uh[0][b]-f.gh[0][0]*F[0]; s[0]=f.us[0][b]-f.gs[0][0]*F[0]; con(eta*D[0]*n2(v[0]),250000.); }
    else { Z fm[2]={z[0]*vm[0],z[1]*vm[1]}; Z um[2],sm[2]; for(int m=0;m<2;m++){ um[m]=f.uh[m][b]-f.gh[m][m]*fm[m]; sm[m]=f.us[m][b]-f.gs[m][m]*fm[m]; }
      auto t=[&](Z a,Z c){Z r=a+c;return Z(r.r*rs2,r.i*rs2);}; v[0]=t(vm[0],vm[1]);F[0]=t(fm[0],fm[1]);u[0]=t(um[0],um[1]);s[0]=t(sm[0],sm[1]);
      if(fam==2) con(eta*D[0]*n2(v[0]),250000.); else con(eta*pw,500000.); } }
  else { if(lin){ // v = vc - M(z)(z-zc)vc holds exactly; it is intersected with the direct enclosure
      Z vc[2],dv[2]; for(int p=0;p<2;p++){ vc[p]=Mc[p][0]*f.Fe[0][b]+Mc[p][1]*f.Fe[1][b]; dv[p]=(z[p]-zc[p])*vc[p]; Pc=Pc+I(wh[b])*(xc[2*p]*n2(vc[p])); }
      for(int p=0;p<2;p++){ Z t=vc[p]-(M[p][0]*dv[0]+M[p][1]*dv[1]); Z o=M[p][0]*f.Fe[0][b]+M[p][1]*f.Fe[1][b]; v[p]=Z(meet(t.r,o.r),meet(t.i,o.i)); }
      for(int k=0;k<2;k++){ Z S; for(int i=0;i<2;i++){ Z cj(v[i].r,-v[i].i); Z q=cj*(M[i][k]*v[k]); S=S+Z(D[i]*q.r,D[i]*q.i); } g[2*k]=g[2*k]+I(wh[b])*(I(.5)*n2(v[k])-S.r); g[2*k+1]=g[2*k+1]-I(wh[b])*(I(f.w)*S.i); } }
    else for(int p=0;p<2;p++) v[p]=M[p][0]*f.Fe[0][b]+M[p][1]*f.Fe[1][b];
    for(int p=0;p<2;p++){ F[p]=z[p]*v[p]; I e=D[p]*n2(v[p]); pw=pw+e; con(eta*e,250000.);} for(int p=0;p<2;p++){ u[p]=f.uh[p][b]-f.gh[p][0]*F[0]-f.gh[p][1]*F[1]; s[p]=f.us[p][b]-f.gs[p][0]*F[0]-f.gs[p][1]*F[1]; } }
  int nd=fam==3?2:1; for(int p=0;p<nd;p++){ con(n2(v[p]),vl); con(n2(F[p]),fl); con(n2(u[p])*f.iw2,1.44); con(n2(s[p])*f.iw2,Yst2); }
  P=P+I(wh[b])*pw; }
 Q o; o.r=I(rl,rh); o.P=P*I(.5); if(lin){ o.Pc=Pc*I(.5); I t=o.Pc; for(int k=0;k<4;k++){ o.g[k]=g[k]; t=t+g[k]*(x[k]-xc[k]); } o.P=meet(o.P,t);} return o; }
static I annual(const I*x,bool&sure){ I E(0,0); int nd=fam==1?1:2; d park=-500.*nd; bool lin=fam==3&&(x[0].h>x[0].l||x[1].h>x[1].l||x[2].h>x[2].l||x[3].h>x[3].l); I R(0,0),Rc(0,0),G[4]={I(0,0),I(0,0),I(0,0),I(0,0)};
 for(auto&f:fq){ Q q=eval(f,x,lin); for(int j=0;j<5;j++) if(f.wt[j]>0){ I a2=sq(I(H[j]))*I(.125); I r=q.r*a2; I k=I(.8096,.80960000000000011)*a2; I net=k*q.P-I(1880.*nd); d cap=(.92*125000-1880)*nd+1e-6;
   d lo,hi; if(r.l>1){lo=hi=park;} else { hi=max(park,min(net.h,cap)); lo=r.h<=1?max(park,net.l):park; if(!(hi<=cap)) hi=cap; }
   if(lin&&r.h<=1&&net.l>=park){ I w=I(f.wt[j]); R=R+I(lo,hi)*w; Rc=Rc+(k*q.Pc-I(1880.*nd))*w; for(int m=0;m<4;m++) G[m]=G[m]+w*(k*q.g[m]); } // surely running cells are bounded jointly by the mean-value form
   else E=E+I(lo,hi)*I(f.wt[j]); } }
 if(lin){ for(int m=0;m<4;m++) Rc=Rc+G[m]*(x[m]-I((x[m].l+x[m].h)/2)); E=E+I(min(R.l,Rc.l),min(R.h,Rc.h)); }
 return (E+I(park*parkw))*I(.00876,.0087600000000000004); }
static vector<vector<Z>> minv(vector<vector<Z>> a){ int n=a.size(); vector<vector<Z>> b(n,vector<Z>(n)); for(int i=0;i<n;i++)b[i][i]=Z(1,0); for(int c=0;c<n;c++){ int p=c;d best=-1; for(int r=c;r<n;r++){I m=n2(a[r][c]);if(m.l>best){best=m.l;p=r;}} swap(a[p],a[c]);swap(b[p],b[c]); Z k=zinv(a[c][c]); for(int j=0;j<n;j++){a[c][j]=a[c][j]*k;b[c][j]=b[c][j]*k;} for(int r=0;r<n;r++) if(r!=c){Z t=a[r][c]; for(int j=0;j<n;j++){a[r][j]=a[r][j]-t*a[c][j];b[r][j]=b[r][j]-t*b[c][j];}} } return b; }
struct Node{d hi;array<I,4>x;bool operator<(const Node&o)const{return hi<o.hi;}};
int main(int c,char**v){ setvbuf(stdout,0,_IOLBF,0); fam=atoi(v[2]); d tol=atof(v[3]); long lim=atol(v[4]); d Imax=c>5?atof(v[5]):2e6; ifstream in(v[1]); int nf; in>>nb>>nf>>NH; wh.resize(NH); for(auto&x:wh)in>>x; in>>parkw; d M1,m2,K1,K2,Yst; in>>M1>>m2>>K1>>K2>>Yst; Yst2=Yst*Yst; Yst2=dn(dn(Yst2)); 
 int n=nb; for(int t=0;t<nf;t++){ Fq f; in>>f.w; for(auto&x:f.wt)in>>x; vector<vector<d>> A(n,vector<d>(n)),B=A; for(auto&r:A)for(auto&x:r)in>>x; for(auto&r:B)for(auto&x:r)in>>x; vector<vector<Z>> F(NH,vector<Z>(n)); for(auto&r:F)for(auto&x:r){d a,b;in>>a>>b;x=Z(a,b);} 
  I w(f.w); f.iw2=inv(sq(w)); f.vlim2=min(2.25,dn(dn(1.44*f.w*f.w))); vector<vector<Z>> Z0(n,vector<Z>(n)); for(int i=0;i<n;i++)for(int j=0;j<n;j++){ I m=I(A[i][j]); if(i==j) m=m+I(i%2?m2:M1); I x=w*m; if(i==j) x=x-I(i%2?K2:K1)*inv(w); Z0[i][j]=Z(I(B[i][j]),-x);} 
  bool modal=fam==2||fam==4; int ports=n/2; vector<vector<Z>> G; if(modal){ // even/odd reduction of exactly exchange-symmetric data
    for(int m=0;m<2;m++){ vector<vector<Z>> S(2,vector<Z>(2)); for(int i=0;i<2;i++)for(int j=0;j<2;j++) S[i][j]=m?Z0[i][j]-Z0[i][j+2]:Z0[i][j]+Z0[i][j+2]; auto g=minv(S); Z Y=g[0][0]-g[0][1]-g[1][0]+g[1][1]; f.Ze[m]=zinv(Y); f.gh[m][m]=g[0][0]-g[0][1]; f.gs[m][m]=g[1][0]-g[1][1]; for(int b=0;b<NH;b++){ Z fh=m?F[b][0]-F[b][2]:F[b][0]+F[b][2],fs=m?F[b][1]-F[b][3]:F[b][1]+F[b][3]; fh=Z(fh.r*rs2,fh.i*rs2);fs=Z(fs.r*rs2,fs.i*rs2); Z uu=g[0][0]*fh+g[0][1]*fs,ss=g[1][0]*fh+g[1][1]*fs; f.uh[m].push_back(uu);f.us[m].push_back(ss);f.Fe[m].push_back(f.Ze[m]*(uu-ss)); } } }
  else { G=minv(Z0); Z Y[2][2]; for(int p=0;p<ports;p++)for(int q=0;q<ports;q++){ f.gh[p][q]=G[2*p][2*q]-G[2*p][2*q+1]; f.gs[p][q]=G[2*p+1][2*q]-G[2*p+1][2*q+1]; Y[p][q]=f.gh[p][q]-f.gs[p][q]; } if(ports==1){f.Ze[0]=zinv(Y[0][0]);} else { Z k=zinv(Y[0][0]*Y[1][1]-Y[0][1]*Y[1][0]); f.Y4[0][0]=Y[1][1]*k;f.Y4[1][1]=Y[0][0]*k;f.Y4[0][1]=Z()-Y[0][1]*k;f.Y4[1][0]=Z()-Y[1][0]*k; }
    for(int p=0;p<ports;p++) f.Fe[p].resize(NH); for(int b=0;b<NH;b++){ Z q[2]; for(int p=0;p<ports;p++){ Z uu,ss; for(int j=0;j<n;j++){uu=uu+G[2*p][j]*F[b][j];ss=ss+G[2*p+1][j]*F[b][j];} f.uh[p].push_back(uu);f.us[p].push_back(ss);q[p]=uu-ss;} if(ports==1) f.Fe[0][b]=f.Ze[0]*q[0]; else for(int p=0;p<2;p++) f.Fe[p][b]=f.Y4[p][0]*q[0]+f.Y4[p][1]*q[1]; } }
  fq.push_back(f);} 
 int dim=fam<=2?2:4; priority_queue<Node> pq; Node r; for(int k=0;k<4;k++) r.x[k]=k%2?I(0,Imax):I(5e4,1e6); bool s; r.hi=annual(r.x.data(),s).h; pq.push(r); d best=-1e9; array<I,4> bx=r.x; long it=0; d pruned=-1e9; 
 auto tryp=[&](array<I,4> x){ for(int k=0;k<4;k++){ d m=round((x[k].l+x[k].h)/2); x[k]=I(m);} d l=annual(x.data(),s).l; if(l>best){best=l;bx=x;} };
 if(c>6){ // local search start from given points: argv[6..] as D I pairs in SI
   array<I,4> x=r.x; for(int k=0;k<dim&&6+k<c;k++) x[k]=I(atof(v[6+k])); tryp(x);} 
 mt19937_64 rg(1); { uniform_real_distribution<d> U(0,1); normal_distribution<d> N(0,1); for(int k=0;k<4000;k++){ array<I,4> x; for(int j=0;j<4;j++) x[j]=I(r.x[j].l+U(rg)*(r.x[j].h-r.x[j].l)); tryp(x);} for(int k=0;k<20000;k++){ d sg=pow(10,-1-3.5*k/20000.); array<I,4> x=bx; for(int j=0;j<dim;j++) if(U(rg)<.6){ d q=(r.x[j].h-r.x[j].l); x[j]=I(min(r.x[j].h,max(r.x[j].l,x[j].l+q*sg*N(rg)))); } tryp(x);} }
 printf("start %.6f\n",best); while(!pq.empty()){ Node a=pq.top(); if(a.hi<=best+tol||it>=lim) break; pq.pop(); int k=0;d w=-1; for(int j=0;j<dim;j++){ d q=(a.x[j].h-a.x[j].l)/(r.x[j].h>r.x[j].l?r.x[j].h-r.x[j].l:1); if(q>w){w=q;k=j;} } d m=(a.x[k].l+a.x[k].h)/2; for(int h=0;h<2;h++){ Node b=a; b.x[k]=h?I(m,a.x[k].h):I(a.x[k].l,m); if(fam==3&&b.x[0].h<b.x[2].l){continue;} // device exchange: D1>=D2 without loss
   b.hi=min(a.hi,annual(b.x.data(),s).h); if((it&15)==0) tryp(b.x); if(b.hi>best) pq.push(b); } it++; if(it%200000==0){printf("  %ld best %.5f upper %.5f open %zu\n",it,best,pq.top().hi,pq.size());fflush(stdout);} }
 d up=pq.empty()?best:max(best,pq.top().hi); I e=annual(bx.data(),s); printf("RESULT %s family %d Imax %.0f lower %.6f upper %.6f splits %ld open %zu design",v[1],fam,Imax,best,up,it,pq.size()); for(int k=0;k<dim;k++) printf(" %.0f",bx[k].l); printf("\n"); 
 for(auto&f:fq){ Q q=eval(f,bx.data()); printf("  w %.6f largest constraint ratio per m2 %.6f mean mech power %.3f W per m2 :",f.w,q.r.h,q.P.h); for(int j=0;j<5;j++) printf(" %s",f.wt[j]>0?(q.r.h*H[j]*H[j]/8<=1?"run":"park"):"-"); printf("\n"); } }
