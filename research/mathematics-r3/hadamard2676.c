/* Study 34: search for four +-1 circulant sequences of length n = 669 whose periodic
   autocorrelations sum to zero off the origin.  With the Goethals-Seidel array such a
   quadruple gives a Hadamard matrix of order 4n = 2676.

   Energy  E = sum_{j=1}^{n-1} ( P_A(j)+P_B(j)+P_C(j)+P_D(j) )^2,  E = 0 iff the
   quadruple works.  Simulated annealing on single-entry flips, with the autocorrelation
   sums recomputed incrementally.

   usage: hadamard2676 SEED [SECONDS] [SYMMETRIC]                                                */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 669
static int s[4][N];
static long long P[N];           /* P[j] = sum over the four sequences of PAF(j), j=1..N-1 */

static unsigned long long rs;
static double rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
static int rndi(int m){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (int)((rs>>11)%m); }

static void full_paf(void){
    for(int j=1;j<N;j++){
        long long t=0;
        for(int q=0;q<4;q++){ long long u=0; for(int i=0;i<N;i++) u+=s[q][i]*s[q][(i+j)%N]; t+=u; }
        P[j]=t;
    }
}
static long long energy(void){ long long e=0; for(int j=1;j<N;j++) e+=P[j]*P[j]; return e; }

/* change of P[j] when the symmetric pair s[q][i], s[q][n-i] flips sign */
static void delta(int q,int i,long long *d){
    for(int j=1;j<N;j++){
        int a=s[q][(i+j)%N], b=s[q][(i-j+N)%N];
        d[j] = -2LL*s[q][i]*(a+b);
        if(((2*j)%N)==0) d[j] = -2LL*s[q][i]*a;      /* self-paired shift */
    }
}

/* delta for flipping the symmetric pair {i, N-i} (i != 0); recomputed exactly */
static int SYM=0;
static void flip_pair(int q,int i){ s[q][i]=-s[q][i]; if(i && SYM) s[q][N-i]=-s[q][N-i]; }
/* exact change of P[j] when the two positions i1,i2 of sequence q flip together */
static void delta2(int q,int i1,int i2,long long *d){
    const int *a=s[q];
    for(int j=1;j<N;j++){
        long long t = (long long)a[i1]*a[(i1+j)%N] + (long long)a[i2]*a[(i2+j)%N]
                    + (long long)a[(i1-j+N)%N]*a[i1] + (long long)a[(i2-j+N)%N]*a[i2];
        if(((i1+j)%N)==i2) t -= 2LL*a[i1]*a[i2];
        if(((i2+j)%N)==i1) t -= 2LL*a[i2]*a[i1];
        d[j] = -2*t;
    }
}

int main(int argc,char**argv){
    rs = (argc>1? strtoull(argv[1],0,10) : 1) * 6364136223846793005ULL + 1442695040888963407ULL;
    double secs = argc>2? atof(argv[2]) : 600.0;
    SYM = argc>3? atoi(argv[3]) : 0;
    for(int q=0;q<4;q++){
        for(int i=0;i<N;i++) s[q][i] = rnd()<0.5? -1: 1;
        if(SYM) for(int i=1;i*2<N;i++) s[q][N-i]=s[q][i];
    }
    full_paf();
    long long E=energy(), best=E;
    long long *d=malloc(sizeof(long long)*N);
    clock_t t0=clock(); long long steps=0;
    double T0=4.0*N*N, T=T0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
        for(int inner=0; inner<2000; inner++){
            int q=rndi(4), i=SYM? 1+rndi((N-1)/2) : rndi(N);
            long long dE;
            if(SYM){
                delta2(q,i,N-i,d);
                dE=0; for(int j=1;j<N;j++) dE += 2*P[j]*d[j] + d[j]*d[j];
            } else {
                delta(q,i,d);
                dE=0; for(int j=1;j<N;j++) dE += 2*P[j]*d[j] + d[j]*d[j];
            }
            if(dE<=0 || rnd() < exp(-(double)dE/T)){
                for(int j=1;j<N;j++) P[j]+=d[j];
                flip_pair(q,i);
                E+=dE;
                if(E<best){ best=E;
                    if(best==0){
                        printf("SOLUTION seed %s sym %d\n", argc>1?argv[1]:"1", SYM);
                        for(int qq=0;qq<4;qq++){ for(int ii=0;ii<N;ii++) putchar(s[qq][ii]>0?'+':'-'); putchar('\n'); }
                        fflush(stdout); return 0;
                    }
                }
            }
            steps++;
        }
        T = T0 * exp(-3.0*((double)(clock()-t0)/CLOCKS_PER_SEC)/secs);
        if(T<1e-3){
            for(int q=0;q<4;q++){ for(int i=0;i<N;i++) s[q][i]=rnd()<0.5?-1:1; if(SYM) for(int i=1;i*2<N;i++) s[q][N-i]=s[q][i]; }
            full_paf(); E=energy(); T=T0;
        }
    }
    printf("RESULT seed %s sym %d best_energy %lld steps %lld (0 would be a Hadamard matrix of order 2676)\n",
           argc>1?argv[1]:"1", SYM, best, steps);
    return 0;
}
