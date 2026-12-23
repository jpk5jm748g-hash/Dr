// Set-cover search for Study 26: cover D_5 (6928 points) by central hyperplanes
// Sets: all primitive normals of height <= 12 with coverage >= 3 (my own enumeration).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int W;            /* words per row, read from sets.bin */
static int NP, NS;
static uint64_t *S;    /* NS * W */
#define WMAX 256
static int *HGT, *CNT;

static inline int popcnt_and_not(const uint64_t *a, const uint64_t *cov){
    int c=0; for(int i=0;i<W;i++) c+=__builtin_popcountll(a[i]&~cov[i]); return c;
}
static unsigned long long rng_s=88172645463325252ULL;
static inline unsigned long long rnd(void){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }

static int greedy(int *out, uint64_t *cov, int start){
    int k=start;
    for(;;){
        int rem=0; for(int i=0;i<W;i++) rem+=__builtin_popcountll(~cov[i]);
        if(rem<=0) break;
        int best=-1,bv=-1, ties[64], nt=0;
        for(int s=0;s<NS;s++){
            int v=popcnt_and_not(S+(size_t)s*W, cov);
            if(v>bv){ bv=v; best=s; nt=0; ties[nt++]=s; }
            else if(v==bv && nt<64) ties[nt++]=s;
        }
        if(bv<=0) return -1;
        best = ties[rnd()%nt];
        for(int i=0;i<W;i++) cov[i]|=S[(size_t)best*W+i];
        out[k++]=best;
        if(k>200) return -1;
    }
    return k;
}

int main(int argc,char**argv){
    FILE*f=fopen("sets.bin","rb");
    fread(&NP,4,1,f); fread(&NS,4,1,f);
    W=(NP+63)/64;
    S=malloc((size_t)NS*W*8); HGT=malloc(NS*4); CNT=malloc(NS*4);
    fread(HGT,4,NS,f); fread(CNT,4,NS,f); fread(S,8,(size_t)NS*W,f); fclose(f);
    fprintf(stderr,"points %d sets %d\n",NP,NS);
    uint64_t full[WMAX]; memset(full,0,sizeof(uint64_t)*W);
    for(int i=0;i<NP;i++) full[i>>6]|=1ULL<<(i&63);
    int bestk=1000, bestsol[256];
    long iters = argc>1? atol(argv[1]) : 200;
    if(argc>2) rng_s = strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
    for(long it=0; it<iters; it++){
        uint64_t cov[WMAX]; for(int i=0;i<W;i++) cov[i]=~full[i];
        int sol[256];
        int k=greedy(sol,cov,0);
        if(k<0) continue;
        /* local search: drop r random sets, re-greedy */
        for(int round=0; round<400 && k>0; round++){
            int r = 2 + (int)(rnd()%3);
            if(r>=k) r=1;
            int keep[256], nk=0;
            char drop[256]; memset(drop,0,sizeof drop);
            for(int t=0;t<r;t++) drop[rnd()%k]=1;
            uint64_t cov2[WMAX]; for(int i=0;i<W;i++) cov2[i]=~full[i];
            for(int t=0;t<k;t++) if(!drop[t]){ keep[nk++]=sol[t]; for(int i=0;i<W;i++) cov2[i]|=S[(size_t)sol[t]*W+i]; }
            int k2=greedy(keep,cov2,nk);
            if(k2>0 && k2<=k){ memcpy(sol,keep,k2*sizeof(int)); k=k2; }
        }
        if(k<bestk){ bestk=k; memcpy(bestsol,sol,k*sizeof(int));
            fprintf(stderr,"iter %ld cover size %d\n",it,k);
            FILE*g=fopen("best_cover.txt","w");
            fprintf(g,"%d\n",k);
            for(int t=0;t<k;t++) fprintf(g,"%d %d %d\n",bestsol[t],HGT[bestsol[t]],CNT[bestsol[t]]);
            fclose(g);
        }
    }
    printf("best %d\n",bestk);
    return 0;
}
