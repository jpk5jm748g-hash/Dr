// Items 229, 247, 248 (lower bounds), 255, 263 and the base optimum C*.
#include "cov.h"
int main(int c,char**v){scores(v[1]);
 {ll m=0,m1=0;for(int a=0;a<7;a++)for(int b=0;b<7;b++){m=std::max(m,SC[a][b]);if(!a)m1=std::max(m1,SC[a][b]);}printf("largest scores: first year %s515/3518, later %s783/3518\n",m1*3518==515*WW?"= ":"!= ",m*3518==783*WW?"= ":"!= ");
  Pro P{{1,1,1,1,1},{m1,m,m,m,m},WW,{0,0,0,0,0},2.75,0};Rep r=cover(P,5000000);printf("229: total dose <= 11/4 with free scores: nodes %lld rejected %lld done %d\n",r.nodes,r.rej,r.done);}
 {std::vector<V5> a;paths({1,1,1,1,1},false,a);size_t n=a.size();std::sort(a.begin(),a.end());size_t d=std::unique(a.begin(),a.end())-a.begin();a=pareto(a);printf("word paths %zu distinct %zu maximal %zu\n",n,d,a.size());
  M5 m{1,1,1,1,1};V5 s=wsc(PA);auto R=refT<Q>(m,s,Iv<Q>(0),Iv<Q>(0));Ref r=ref(m,s,I(0),I(0));printf("C* in [%s, %s]\n",qs(1+R.lo/2).c_str(),qs(1+R.hi/2).c_str());ll N=0;bool ok=true;int hit=0;
  for(auto&e:a){Ref q=ref(m,e,I(0),I(0));bool me=e==s;hit+=me;Pro P{m,e,WW,{0,0,0,0,0},r.hi,0};if(me||(q.ok&&q.lo>r.hi))P.r=&q;Rep k=cover(P,2000000);N+=k.nodes;ok&=k.done;printf("  envelope %lld %lld %lld %lld %lld %s sum %s nodes %lld dual %lld done %d\n",e[0],e[1],e[2],e[3],e[4],me?"(optimal)":"",q.ok?qs(q.lo,10).c_str():"none",k.nodes,k.dual,k.done);}
  printf("base optimum: optimal vector is maximal %d, all closed %d, nodes %lld\n",hit,ok,N);}
 {M5 m{1,1,1,1,1};V5 h{1,1,1,1,1};Pro P{m,h,2,{0,0,0,0,0},up(727/500.),0};std::vector<Box> K;P.useKeep=true;P.keep=&K;double L[5]={0,.060,.103,.343,.546},H[5]={.100,.261,.304,.544,.747};for(int i=0;i<5;i++)P.kl[i]=up(L[i]),P.kh[i]=dn(H[i]);P.kl[0]=0;
  Rep r=cover(P,5000000);printf("247: full cube, total <= 727/500: nodes %lld rejected %lld inside the stated box %lld done %d\n",r.nodes,r.rej,r.kept,r.done);
  auto R=refT<Q>(m,h,Iv<Q>(0),Iv<Q>(0),2);Ref q=ref(m,h,I(0),I(0),2);P.useKeep=false;P.r=&q;r=cover(P,5000000);printf("248: C+ in [%s, %s]; cover with dual test nodes %lld rejected %lld dual %lld done %d\n",qs(1+R.lo/2).c_str(),qs(1+R.hi/2).c_str(),r.nodes,r.rej,r.dual,r.done);printf("     doses");for(int i=0;i<5;i++)printf(" %s",qs(R.u[i].mid(),20).c_str());puts("");}
 {ll N=0,E=0;bool ok=true,dom=true;int tot=0,all99=0;ll rel=0;for(int k=0;k<32;k++){M5 m;int s=0;for(int i=0;i<5;i++){m[i]=k>>i&1;s+=m[i];}std::vector<V5> a,b;paths(m,true,a);paths(m,false,b);a=pareto(a);rel+=b.size();all99+=a.size();for(auto&x:b){bool d=false;for(auto&y:a){bool g=true;for(int i=0;i<5;i++)g&=y[i]>=x[i];if(g){d=true;break;}}dom&=d;}
   if(m[1]&&m[2]&&m[3]&&m[4])continue;tot++;for(auto&e:a){Pro P{m,e,WW,{0,0,0,0,0},10,0};Rep r=cover(P,2000000);N+=r.nodes;E++;ok&=r.done;}}
  printf("255: masks %d envelopes %lld nodes %lld all excluded %d; maximal vectors over 32 masks %d, relaxed paths %lld dominated %d\n",tot,E,N,ok,all99,rel,dom);}
 {ll N=0;int n=0;bool ok=true;for(int k=0;k<32;k++){M5 m;int s=0;for(int i=0;i<5;i++){m[i]=k>>i&1;s+=m[i];}if(s>2)continue;n++;V5 h;for(int i=0;i<5;i++)h[i]=m[i];Pro P{m,h,2,{0,0,0,0,0},10,0};Rep r=cover(P,2000000);N+=r.nodes;ok&=r.done;}printf("263: masks with at most two active dates %d nodes %lld all excluded %d\n",n,N,ok);}
 {M5 m{1,1,1,1,1};V5 s=wsc(PA);Ref r=ref(m,s,I(0),I(0));Pro P{m,s,WW,{0,0,0,0,0},r.lo-1e-4,0};Rep a=cover(P,200000);P.cap=r.hi+1e-3;Rep b=cover(P,200000);printf("control: just below the optimum the search ends without help %s; just above it, without the reference path, it does not end %s\n",a.done?"yes":"NO, FAIL",b.done?"NO, FAIL":"yes");}
}
