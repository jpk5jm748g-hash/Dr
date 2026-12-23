// Exact viability kernel: four equal surface cells + one protected aquifer, one permanent
// surface-cell isolation at any monthly boundary, separate intake limits, layered drought automaton.
// Admissible stocks are convex up-closed polygons in (g,s), stored by integer vertices (unit 1e-6 m3).
// IN=1: every vertex is rounded up, so the computed set is contained in the exact set (feasibility proof).
// IN=0: every vertex is rounded down, so the computed set contains the exact set (impossibility proof).
// Only 64/128-bit integer arithmetic decides feasibility. Doubles appear only in the forward test.
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef __int128 LL; typedef pair<ll,ll> P; typedef vector<P> C;
const ll U1=1000000, INF=LLONG_MAX/4; struct Q{ll n,d;}; Q D_,A_,al,G,R[12]; bool IN;
struct E{int t,a,dry,b;}; struct Lay{int T; vector<int> n; vector<vector<E>> e;}; map<int,Lay> L; struct S{string nm; vector<ll> I;}; vector<S> ser;
static ll fl(LL a,LL b){ if(b<0){a=-a;b=-b;} LL q=a/b; if(q*b>a) q--; return (ll)q; } static ll ce(LL a,LL b){ return -fl(-a,b); }
static ll rd(LL a,LL b){ return IN?ce(a,b):fl(a,b); }
struct Ln{ll y;LL n;ll d;}; // y+n/d
static Ln at(const C&c,ll g){ if(g>=c.back().first) return {c.back().second,0,1}; int i=upper_bound(c.begin(),c.end(),g,[](ll x,const P&p){return x<p.first;})-c.begin(); const P&u=c[i-1],&v=c[i]; return {u.second,(LL)(v.second-u.second)*(g-u.first),v.first-u.first}; }
static int cmp(const Ln&a,const Ln&b){ LL x=(LL)(a.y-b.y)*a.d*b.d+a.n*b.d-b.n*a.d; return x>0?1:x<0?-1:0; }
static ll val(const Ln&a){ return a.y+rd(a.n,a.d); }
static C hull(const C&c){ C r; for(auto&p:c){ if(!r.empty()&&p.second>=r.back().second) continue; if(!r.empty()&&p.first==r.back().first) r.pop_back(); 
  while(r.size()>1){ auto&a=r[r.size()-2],&b=r.back(); LL x=(LL)(b.first-a.first)*(p.second-a.second)-(LL)(p.first-a.first)*(b.second-a.second); if(x<=0) r.pop_back(); else break;} r.push_back(p);} return r; }
static C meet(const C&a,const C&b){ if(a.empty()||b.empty()) return {}; vector<ll> x; for(auto&p:a)x.push_back(p.first); for(auto&p:b)x.push_back(p.first); sort(x.begin(),x.end()); x.erase(unique(x.begin(),x.end()),x.end());
 ll g0=max(a[0].first,b[0].first),pg=0; int ps=0; bool h=false; C r; for(ll g:x){ if(g<g0) continue; Ln u=at(a,g),v=at(b,g); int s=cmp(u,v);
  if(h&&ps*s<0){ ll lo=pg,hi=g; while(hi-lo>1){ ll m=lo+(hi-lo)/2; if(cmp(at(a,m),at(b,m))==ps) lo=m; else hi=m; } Ln c=at(a,hi),d=at(b,hi),e=at(a,lo),f=at(b,lo);
   if(IN){ r.push_back({lo,max(val(e),val(f))}); r.push_back({hi,max(val(c),val(d))}); } else r.push_back({lo,max(val(c),val(d))}); }
  r.push_back({g,max(val(u),val(v))}); pg=g;ps=s;h=true;} sort(r.begin(),r.end()); return hull(r); }
static C mink(const C&a,P p,P q){ if(a.empty()) return {}; C e; for(size_t i=1;i<a.size();i++) e.push_back({a[i].first-a[i-1].first,a[i].second-a[i-1].second}); P s={q.first-p.first,q.second-p.second};
 if(s.first>0&&s.second<0){ size_t i=0; while(i<e.size()&&(LL)e[i].second*s.first<(LL)s.second*e[i].first) i++; e.insert(e.begin()+i,s); C r{{a[0].first+p.first,a[0].second+p.second}}; for(auto&x:e) r.push_back({r.back().first+x.first,r.back().second+x.second}); return hull(r);} 
 P m={min(p.first,q.first),min(p.second,q.second)}; if(IN) m={max(p.first,q.first),max(p.second,q.second)}; C r=a; for(auto&x:r){x.first+=m.first;x.second+=m.second;} return r; }
static C box(const C&c,ll gc,ll sc){ if(c.empty()||c[0].first>gc) return {}; if(val(at(c,gc))>sc) return {}; C r; ll g=c[0].first; size_t i=0; if(c[0].second>sc){ i=1; while(i<c.size()&&c[i].second>sc) i++; if(i==c.size()) return {}; auto&u=c[i-1],&v=c[i]; g=u.first+rd((LL)(u.second-sc)*(v.first-u.first),u.second-v.second); if(g>gc) return {}; r.push_back({g,sc}); }
 for(;i<c.size();i++) if(c[i].first>=g&&c[i].first<=gc) r.push_back(c[i]); if(c.back().first>gc) r.push_back({gc,val(at(c,gc))}); return hull(r); }
static size_t peak=0; static long edges=0; static size_t vio=0;
struct Keep{ vector<vector<C>> pm,pk; };
bool ok(const S&se,ll Cs,ll G0,bool real,Keep*kp=nullptr,bool fault=true,ll U=80000*U1,ll V=35000*U1){ const Lay&l=L[se.I.size()]; int T=l.T; ll D=rd((LL)D_.n*U1,D_.d),A=rd((LL)A_.n*U1,A_.d); ll B=IN? ce((LL)A_.n*U1,A_.d)-fl((LL)D_.n*U1,D_.d) : fl((LL)A_.n*U1,A_.d)-ce((LL)D_.n*U1,D_.d);
 ll CsM=IN?fl((LL)3*Cs,4):ce((LL)3*Cs,4); vector<C> M(l.n[T],C{{0,0}}),K=M; if(kp){kp->pm.assign(T,{});kp->pk.assign(T,{});}
 for(int t=T-1;t>=0;t--){ Q r=R[t%12]; vector<C> m(l.n[t]),k(l.n[t]); vector<char> seen(l.n[t],0); ll v=se.I[t]*U1; ll J1=IN?fl((LL)v*al.n,al.d):ce((LL)v*al.n,al.d);
  auto pre=[&](const C&nx,ll J){ if(nx.empty()) return C{}; C c=nx; if(J>0){ ll x1=min(U,J),y1=min(V,J-x1),y2=min(V,J),x2=min(U,J-y2); c=mink(nx,{rd(-(LL)G.n*y2,G.d),rd(-(LL)r.n*x2,r.d)},{rd(-(LL)G.n*y1,G.d),rd(-(LL)r.n*x1,r.d)}); } return meet(c,C{{0,0}}); };
  for(auto&e:l.e[t]){ ll J=e.dry?0:J1; C a=pre(M[e.b],J); m[e.a]=seen[e.a]?meet(m[e.a],a):a; if(fault){ C b=pre(K[e.b],J); k[e.a]=seen[e.a]?meet(k[e.a],b):b;} seen[e.a]=1; edges++; }
  if(kp){kp->pm[t]=m;kp->pk[t]=k;}
  auto wd=[&](C c,ll cap){ if(c.empty()) return c; if(real){ c=meet(c,C{{0,B}}); ll wg=IN?fl((LL)D_.n*U1,D_.d)-B:ce((LL)D_.n*U1,D_.d)-B; c=mink(c,{0,D},{wg+(IN?1:0),B}); } else { c=mink(c,{0,D},{D,0}); c=meet(c,C{{0,A},{A,0}}); } for(auto&p:c){p.first=rd((LL)p.first*G.d,G.n);p.second=rd((LL)p.second*r.d,r.n);} return box(hull(c),G0,cap); };
  for(int i=0;i<l.n[t];i++){ m[i]=wd(m[i],fault?CsM:Cs); if(m[i].empty()) return false; peak=max(peak,m[i].size()); if(fault){ C q=m[i]; for(auto&p:q)p.second=rd((LL)4*p.second,3); k[i]=meet(wd(k[i],Cs),q); k[i]=box(k[i],G0,Cs); if(k[i].empty()) return false; peak=max(peak,k[i].size()); if((int)k[i].size()>4*(T-t)+1) vio++; } }
  M.swap(m);K.swap(k);} return true; }
Q rat(const string&s){ size_t p=s.find('/'); return p==string::npos?Q{stoll(s),1}:Q{stoll(s.substr(0,p)),stoll(s.substr(p+1))}; }
double dv(const C&c,double g){ g=max(g,(double)c[0].first); if(g>=c.back().first) return c.back().second; int i=upper_bound(c.begin(),c.end(),g,[](double x,const P&p){return x<p.first;})-c.begin(); auto&u=c[i-1],&v=c[i]; return u.second+(double)(v.second-u.second)*(g-u.first)/(v.first-u.first); }
// forward test of the kernel policy (doubles, tolerance 1 litre)
double forwardTest(const S&se,ll Cs,ll G0,const Keep&kp,int paths,long&steps){ const Lay&l=L[se.I.size()]; mt19937_64 rg(20261224); double worst=1e300,D=(double)D_.n/D_.d*U1,A=(double)A_.n/A_.d*U1,B=A-D,g_=(double)G.n/G.d; 
 for(int z=0;z<paths;z++){ double s=Cs,g=G0,cap=Cs; int q=0; bool f=false; int tf=z%(l.T+1); for(int t=0;t<l.T;t++){ if(t==tf){f=true;s*=.75;cap*=.75;} double r=(double)R[t%12].n/R[t%12].d,a=s*r,b=g*g_; const C&N=(f?kp.pm:kp.pk)[t][q]; double lo=max(0.0,0.0),hi=min(b-max(0.0,(double)N[0].first),D-B); auto mg=[&](double w){return min(a-(D-w)-dv(N,b-w),a-(D-w)-B);}; for(int i=0;i<60;i++){ double x=lo+(hi-lo)/3,y=hi-(hi-lo)/3; if(mg(x)<mg(y)) lo=x; else hi=y; } double w=(lo+hi)/2; worst=min(worst,mg(w)/U1); worst=min(worst,(a-(D-w)-B)/U1); a-=D-w; b-=w;
   vector<const E*> o; for(auto&e:l.e[t]) if(e.a==q) o.push_back(&e); const E*e=nullptr; for(auto p:o) if(p->dry&&rg()%10<8) e=p; if(!e) e=o[rg()%o.size()]; double J=e->dry?0:se.I[t]*0.9*U1; double be=-1e300,bx=0,by=0; double ylo=max(0.0,J-80000.*U1),yhi=min({J,35000.*U1,(G0-b)/g_}); if(ylo>yhi) ylo=yhi; 
   // refill: choose the split that leaves most room above the next admissible frontier
   q=e->b; double br=(double)R[(t+1)%12].n/R[(t+1)%12].d; auto tryy=[&](double y){ double x=min({J-y,80000.*U1,(cap-a)/r}); double ss=a+r*x,gg=b+g_*y,m=0; if(t+1<l.T){ m=1e300; for(int ff=f?1:0;ff<2;ff++){ const C&n=(ff?kp.pm:kp.pk)[t+1][q]; double sa=(ff&&!f?.75:1.)*ss*br,sb=gg*g_; double best=-1e300; double l2=0,h2=min(sb-max(0.0,(double)n[0].first),D-B); if(h2<0){m=min(m,h2-1e12);continue;} auto m2=[&](double w){return min(sa-(D-w)-dv(n,sb-w),sa-(D-w)-B);}; for(int i=0;i<45;i++){ double X=l2+(h2-l2)/3,Y=h2-(h2-l2)/3; if(m2(X)<m2(Y)) l2=X; else h2=Y; } best=m2((l2+h2)/2); m=min(m,best);} } if(m>be){be=m;bx=x;by=y;} return m; }; for(int i=0;i<40;i++){ double X=ylo+(yhi-ylo)/3,Y=yhi-(yhi-ylo)/3; if(tryy(X)<tryy(Y)) ylo=X; else yhi=Y; } tryy((ylo+yhi)/2);
   s=a+r*bx; g=b+g_*by; steps++; } } return worst; }
int main(int c,char**v){ ifstream f("inputs.txt"); string a,b,g,h; f>>a>>b>>g>>h; D_=rat(a);A_=rat(b);al=rat(g);G=rat(h); for(auto&x:R){f>>a;x=rat(a);} while(f>>a){ if(a=="LAYER"){ int T,m; f>>T>>m; Lay l; l.T=T; l.n.resize(T+1); for(auto&x:l.n)f>>x; l.e.resize(T); while(m--){E e; f>>e.t>>e.a>>e.dry>>e.b; l.e[e.t].push_back(e);} L[T]=l;} else { S s; int T; f>>s.nm>>T; s.I.resize(T); for(auto&x:s.I)f>>x; ser.push_back(s);} }
 stable_partition(ser.begin(),ser.end(),[](const S&s){return s.nm.find("CanESM5_r10i1p1f1_hist-nat")==0;}); ll G0=atoll(v[1])*U1; int ns=c>2?atoi(v[2]):ser.size();
 auto run=[&](ll Cs,bool re,bool in,int&bad){ IN=in; for(int i=0;i<ns;i++) if(!ok(ser[i],Cs,G0,re)){bad=i;return false;} return true; }; int bad=0; printf("G0 %lld series %d\n",G0/U1,ns);
 for(int re=0;re<2;re++){ ll lo=0,hi=(ll)5000000*U1,crit=0; // critical series first, then all
  auto bis=[&](int i,bool in){ IN=in; ll l0=0,h0=(ll)5000000*U1; while(h0-l0>100){ ll m=(l0+h0)/2; (ok(ser[i],m,G0,re)?h0:l0)=m; } return make_pair(l0,h0); };
  auto p=bis(0,true); hi=p.second; while(!run(hi,re,true,bad)){ crit=bad; auto q=bis(bad,true); hi=max(hi,q.second);} lo=bis(crit,false).first; // fails even with sets rounded outward
  ll gr=ce(hi,(LL)4000*U1)*4000; if(gr>=4000){ int j; IN=false; bool prev=ok(ser[crit],(gr-4000)*U1,G0,re); bool now=run(gr*U1,re,true,j);
  printf("%s: critical series %s\n  surface optimum in (%.6f, %.6f] m3 ; grid 4000: %lld passes %d ; %lld impossible %d ; total %lld\n",re?"daily-contract class":"virtual envelope    ",ser[crit].nm.c_str(),lo/1e6,hi/1e6,gr,now,gr-4000,!prev,gr+G0/U1); fflush(stdout);
  if(re){ double w=1e300; long st=0; for(int i=0;i<ns;i++){ Keep kp; IN=true; ok(ser[i],gr*U1,G0,true,&kp); w=min(w,forwardTest(ser[i],gr*U1,G0,kp,i==crit?421:40,st)); } printf("  forward test of the kernel policy: %ld months, least margin %.6f m3\n",st,w);} } }
 printf("peak vertices %zu ; vertex bound 4(T-t)+1 violated %zu times ; automaton edges processed %ld\n",peak,vio,edges); }
