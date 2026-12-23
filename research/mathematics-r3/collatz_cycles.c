/* Study 14: exhaustive exclusion of nontrivial cycles of the accelerated odd Collatz map
   with at most KMAX odd terms.
   T(n) = (3n+1)/2^a, a = v2(3n+1), on odd n.
   A cycle with k odd terms n_1..n_k and exponents a_1..a_k (sum S) satisfies
        n_1 (2^S - 3^k) = C,  C = sum_{i=1}^{k} 3^{k-i} 2^{A_i},  A_i = a_1+...+a_{i-1}.
   For a nontrivial cycle every n_i >= 3, and 2^S = prod (3 + 1/n_i) in (3^k, (10/3)^k],
   so S is confined to a short window.  We enumerate all exponent vectors in that window
   by depth-first search and test whether n_1 is a positive odd integer that reproduces
   the vector.  Arithmetic is exact in unsigned __int128.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned __int128 u128;
static int KMAX;
static long long nodes=0, hits=0;

static int v2(u128 x){ int c=0; while(!(x&1)){ x>>=1; c++; } return c; }

/* exact test: given k, S and the exponent vector a[], decide whether a cycle exists */
static void test(int k,int S,int *a){
    u128 three=1, two=1;
    /* C = sum_{i=1}^{k} 3^{k-i} 2^{A_i} */
    u128 C=0, p3=1; /* p3 = 3^{k-i} computed backwards */
    int A=0;
    /* compute 3^{k-1} */
    for(int i=0;i<k-1;i++) p3*=3;
    for(int i=0;i<k;i++){
        C += p3 * ((u128)1<<A);
        A += a[i];
        if(i<k-1) p3/=3;
    }
    u128 P2=(u128)1<<S, P3=1;
    for(int i=0;i<k;i++) P3*=3;
    if(P2<=P3) return;
    u128 d=P2-P3;
    if(C % d) return;
    u128 n=C/d;
    if(!(n&1)) return;
    if(n<3) return;              /* n=1 is the trivial cycle */
    /* verify the orbit really has these exponents and closes */
    u128 x=n;
    for(int i=0;i<k;i++){
        u128 y=3*x+1;
        int e=v2(y);
        if(e!=a[i]) return;
        x=y>>e;
    }
    if(x!=n) return;
    hits++;
    printf("CYCLE k=%d S=%d n=%llu\n",k,S,(unsigned long long)n);
}

static int SHARD=0, NSHARD=1;
static long long prefix_counter=0;
static void dfs(int k,int S,int i,int used,int *a){
    nodes++;
    if(i==k-1){ a[i]=S-used; if(a[i]>=1) test(k,S,a); return; }
    int rem=k-1-i;                 /* entries after this one */
    for(int e=1; used+e+rem<=S; e++){
        if(i==2 && NSHARD>1 && (prefix_counter++ % NSHARD)!=SHARD) continue;  /* shard on the third exponent, balanced */
        a[i]=e; dfs(k,S,i+1,used+e,a);
    }
}

int main(int argc,char**argv){
    /* usage: collatz_cycles KMAX [KMIN] [SHARD] [NSHARD] */
    KMAX = argc>1? atoi(argv[1]) : 18;
    int KMIN = argc>2? atoi(argv[2]) : 1;
    SHARD = argc>3? atoi(argv[3]) : 0;
    NSHARD = argc>4? atoi(argv[4]) : 1;
    double l3=1.5849625007211562;             /* log2 3 */
    double lu=1.7369655941662063;             /* log2(10/3) */
    int a[80];
    for(int k=KMIN;k<=KMAX;k++){
        int S0=(int)(k*l3)+1, S1=(int)(k*lu);
        long long n0=nodes;
        for(int S=S0;S<=S1;S++) if(S>=k) dfs(k,S,0,0,a);
        printf("k=%2d  shard %d/%d  S in [%d,%d]  nodes=%lld  cycles found=%lld\n",k,SHARD,NSHARD,S0,S1,nodes-n0,hits);
        fflush(stdout);
    }
    printf("total nodes %lld, nontrivial cycles found %lld\n",nodes,hits);
    return 0;
}
