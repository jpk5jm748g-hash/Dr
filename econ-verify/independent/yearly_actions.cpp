// Items 219, 221: all 13^5 yearly choices in both regimes; exhaustive search with certified signs.
#include "eco.h"
typedef Iv<double> I; struct A{int w,a;}; static std::vector<A> ACT; static I Z;
static ll att,rej,acc,leaf,unk; static int CAPD; static int best[13],hist_[5]; static std::vector<std::array<int,5>> LV; static std::vector<int> LD;
static void dfs(const St<I>&p,int past,int cost){if(p.t==5){leaf++;LV.push_back({hist_[0],hist_[1],hist_[2],hist_[3],hist_[4]});LD.push_back(cost);best[hist_[0]]=std::min(best[hist_[0]],cost);return;}
 for(int k=0;k<13;k++){if(cost+ACT[k].a>CAPD)continue;att++;St<I> n;Mg<I> m;I G=step<I>(p,I(ACT[k].a),C<I>(SC[past][ACT[k].w],WW),Z,&n,&m);
  bool neg=G.h<0,pos=G.l>=0;for(I*q=&m.gov;q<=&m.J;q++){neg|=q->h<0;pos&=q->l>=0;} if(neg){rej++;continue;} if(!pos){unk++;} acc++;hist_[p.t]=k;dfs(n,ACT[k].w,cost+ACT[k].a);}}
int main(int c,char**v){scores(v[1]);ACT.push_back({0,0});for(int w=1;w<7;w++)for(int a=1;a<3;a++)ACT.push_back({w,a});int B[2][13];std::vector<std::array<int,5>> L[2];
 for(int r=0;r<2;r++){Z=C<I>(r?21:19,20);att=rej=acc=leaf=unk=0;LV.clear();LD.clear();CAPD=5;for(int&b:best)b=99;dfs(init<I>(),0,0);int mn=99;for(int k=0;k<13;k++){B[r][k]=best[k];mn=std::min(mn,best[k]);}
  printf("regime %s: transitions %lld rejected %lld admissible %lld undecided %lld complete paths %lld least dose %d\n",r?"21/20":"19/20",att,rej,acc,unk,leaf,mn);L[r]=LV;}
 int com=0,md=99;for(auto&a:L[0])for(auto&b:L[1])if(a==b){com++;int s=0;for(int k:a)s+=ACT[k].a;md=std::min(md,s);}
 int mm=99,k0=-1;for(int k=0;k<13;k++){int q=std::max(B[0][k],B[1][k]);if(q<mm){mm=q;k0=k;}}
 printf("paths feasible in both %d, least common dose %d (cost %g); with the signal: worst dose %d (cost %g), favourable dose %d (cost %g), first action %s\n",com,md,1+md/2.,mm,1+mm/2.,B[1][k0],1+B[1][k0]/2.,WN[ACT[k0].w]);}
