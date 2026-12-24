// 42.7: every twenty-letter word, by distinct block rewards; 42.8: every integer period up to 1981.
#include <cstdio>
#include <vector>
#include <cmath>
#include <map>
#include <algorithm>
typedef long double L;typedef long long ll;
static int R3(int a,int b,int c){if(a==2&&b==0&&c==1)return 1356080;if(a==1&&b==0&&c==2)return 77280;if(a==1&&b==2&&c==0)return 1249820;if(a==2&&b==1&&c==0)return 877680;return 0;} // D0 K1 L2
int main(){L lam[3]={.5L,.8L,.6L},p[3]={1/3.L,.4L,.2L},g[5]={2.83012L,2.25508L,2.13899L,1.90392L,1.8871059723L},t[5]={4,6,8,10,12};
 // blocks: start state 0..8 or 9 (empty) ; end state ; reward -> multiplicity
 std::vector<std::pair<int,ll>> B[10][9];
 for(int s=0;s<10;s++){std::map<std::pair<int,int>,ll> M;for(int w=0;w<81;w++){int h[6]={s/3,s%3,w/27,w/9%3,w/3%3,w%3};int r=0;for(int q=2;q<6;q++){if(s==9&&q<4)continue;r+=R3(h[q-2],h[q-1],h[q]);}M[{h[4]*3+h[5],r}]++;}for(auto&x:M)if(x.first.second)B[s][x.first.first].push_back({x.first.second,x.second});}
 for(L dl:{0.L,.05L,.1L,.2L}){L b=100,d=0,H[5];for(int k=0;k<5;k++){L b2=b*(1+g[k]/100);d=(1+dl)/(1-dl)*((1+t[k]/100)*(b+d)-b2);b=b2;H[k]=1000*17801080.L*d/729;}
  L best=1e18;ll cnt=0,leaf=0;
  struct F{};auto rec=[&](auto&self,int k,int s,L*X,L c,ll m)->void{ if(c>best+1e-9L)return; if(k==5){leaf++;if(c<best-1e-9L){best=c;cnt=m;}else cnt+=m;return;}
   for(int e=0;e<9;e++)for(auto&x:B[s][e]){L Y[3],cc=c,h=H[k]/x.first;for(int i=0;i<3;i++){Y[i]=std::max(h,lam[i]*X[i]);cc+=p[i]*(k<4?(1-lam[i]):1)*Y[i];}self(self,k+1,e,Y,cc,m*x.second);}};
  L X0[3]={0,0,0};rec(rec,0,9,X0,0.2L,1);printf("error %.0Lf%%: least cost %.6Lf, delivery %.6Lf, minimising words %lld\n",dl*100,best,d,cnt);}
 // periods
 ll W=17801080;int first=0;ll nb=0;
 for(int P=2;P<=1981;P++){std::vector<ll> b(P);ll S=0;for(int q=0;q<P;q++){int k=std::min(q,P-q);L v=10000*expl(-18.L*k*k/((L)P*P));ll r=llroundl(v);if(fabsl(fabsl(v-floorl(v))-.5L)<1e-9L){puts("rounding tie");return 1;}b[q]=r;S+=r;}
  // relative loss of K-L pair, all offsets k; sectors grouped by (h, a ratio)
  L bl=1e9;for(int k=0;k<P;k++){int c=std::min((k-1+P)%P,(1-k+P)%P);if(P>=10&&c>4&&c!=std::min(5,P/2))continue; // larger separations are never better (monotone overlap)
   L tot=0;for(int j=1;j<=33;j++){ll aD=66*(j+2),aK=55*(j+3),aL=60*(j+1),mn=std::min(aD,std::min(aK,aL));int h=((k+j%3-j%5)%P+P)%P;ll s=0;for(int q=0;q<P;q++)s+=std::min(aK*b[(q-h+P)%P],aL*b[q]);tot+=23.L*j*(S*(L)mn-s>0?S*(L)mn-s:0);nb++;if(tot/((L)W*S)>bl)break;}
   bl=std::min(bl,tot/((L)W*S));}
  if(P==1980)printf("period 1980: relative loss at least %.6Le\n",bl);
  if(bl<=1e-4L){first=P;// three channels at (0,1,0)
   L tot=0;for(int j=1;j<=33;j++){ll aD=66*(j+2),aK=55*(j+3),aL=60*(j+1),mn=std::min(aD,std::min(aK,aL));int dD=j%2,dK=j%3,dL=j%5;ll s=0;for(int q=0;q<P;q++)s+=std::min(aD*b[((q-dD)%P+P)%P],std::min(aK*b[((q-1-dK)%P+P)%P],aL*b[((q-dL)%P+P)%P]));tot+=23.L*j*(S*(L)mn-s);}
   printf("first period with a pair bound below 1e-4: %d (%.6Le); full loss at offsets (0,1,0): %.6Le; stated %.6Le\n",P,bl,tot/((L)W*S),15965863/159700802602.L);break;}}
}
