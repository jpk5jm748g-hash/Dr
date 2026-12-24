// Exact check of the chain inequality S(k) at every vertex E^h of P_E(k).
// Enumerates all homomorphisms h: Q_k -> Z (|h(x)-h(x^e_i)|=1) with h(0)=0;
// with -DMINZERO only those with min h = h(0) = 0 (one per orbit of the cell-flip group, R is flip-invariant).
// For each, R_h(1+t) = t^2 Z^2 - (t+2)^2 N_k^2 - 4(1+t) sum_{j<k} N_j^2 must have all coefficients >= 0.
// Sharding: vertices assigned in order; the shard is chosen by the values on the first SPLIT vertices.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef K
#define K 6
#endif
#define NV (1<<K)
#define HMAX (K+K+2)
int h[NV]; int y[NV][K+1]; long long binom[2*K+4][2*K+4];
long long cnt=0, bad=0, zero=0; int shard=0, nshard=1, split=0; long long prefixid=0;
double deadline; int timed_out=0;
static void check(void){
  int mn=1<<30; for(int x=0;x<NV;x++) if(h[x]<mn) mn=h[x];
  long long c[K+1][2*K+2]; memset(c,0,sizeof c);
  int D=0;
  for(int x=0;x<NV;x++){int v=h[x]-mn; if(v>D)D=v; for(int j=0;j<=K;j++) c[j][v]+=y[x][j];}
  // t-polys: P_j(t)=sum_v c[j][v] (1+t)^v
  long long P[K+1][2*K+2]; memset(P,0,sizeof P);
  for(int j=0;j<=K;j++) for(int v=0;v<=D;v++) if(c[j][v]) for(int a=0;a<=v;a++) P[j][a]+=c[j][v]*binom[v][a];
  long long sq[K+1][4*K+4]; memset(sq,0,sizeof sq);
  for(int j=0;j<=K;j++) for(int a=0;a<=D;a++) if(P[j][a]) for(int b=0;b<=D;b++) sq[j][a+b]+=P[j][a]*P[j][b];
  long long R[4*K+8]; memset(R,0,sizeof R); int dg=2*D;
  for(int a=0;a<=dg;a++){
    R[a+2]+=sq[0][a];                       // t^2 Z^2
    R[a]-=4*sq[K][a]; R[a+1]-=4*sq[K][a]; R[a+2]-=sq[K][a]; // (t+2)^2 N_k^2
    long long s=0; for(int j=1;j<K;j++) s+=sq[j][a];
    R[a]-=4*s; R[a+1]-=4*s;                 // 4(1+t) sum
  }
  int neg=0,allz=1; for(int a=0;a<=dg+2;a++){ if(R[a]<0) neg=1; if(R[a]) allz=0;}
  cnt++; if(allz) zero++;
  if(neg){ bad++; if(bad<=5){ printf("NEG h="); for(int x=0;x<NV;x++) printf("%d,",h[x]); printf(" R="); for(int a=0;a<=dg+2;a++) printf("%lld ",R[a]); printf("\n"); fflush(stdout);} }
}
static void dfs(int x){
  if(timed_out) return;
  if(x==split){ long long id=prefixid++; if(id%nshard!=shard) return; }
  if(x==NV){ check(); if((cnt&0xFFFFF)==0 && (double)clock()/CLOCKS_PER_SEC>deadline) timed_out=1; return; }
  int lo=-1000,hi=1000,first=1,ok=1,cand[2],nc=0;
  for(int i=0;i<K;i++) if(x>>i&1){ int v=h[x^(1<<i)]; if(first){cand[0]=v-1;cand[1]=v+1;nc=2;first=0;} else {
      int m=0,t[2]; for(int q=0;q<nc;q++) if(cand[q]==v-1||cand[q]==v+1) t[m++]=cand[q]; nc=m; cand[0]=t[0]; cand[1]=t[1]; if(!nc) return; } }
  for(int q=0;q<nc;q++){
#ifdef MINZERO
    if(cand[q]<0) continue;
#endif
    h[x]=cand[q]; dfs(x+1);
  }
  (void)lo;(void)hi;(void)ok;
}
int main(int argc,char**argv){
  if(argc>1) shard=atoi(argv[1]); if(argc>2) nshard=atoi(argv[2]); if(argc>3) split=atoi(argv[3]);
  deadline = argc>4? atof(argv[4]) : 1e18;
  if(nshard==1) split=-1;
  for(int n=0;n<2*K+4;n++){binom[n][0]=1; for(int a=1;a<=n;a++) binom[n][a]=binom[n-1][a-1]+(a<=n-1?binom[n-1][a]:0);}
  for(int x=0;x<NV;x++){ y[x][0]=1; for(int j=1;j<=K;j++) y[x][j]=y[x][j-1]*((x>>(j-1)&1)?-1:1);}
  h[0]=0; dfs(1);
  printf("K=%d shard=%d/%d homs=%lld negative=%lld identically_zero=%lld complete=%d\n",K,shard,nshard,cnt,bad,zero,!timed_out);
  return timed_out?2:0;
}
