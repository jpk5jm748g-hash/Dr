#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int L[4]={2730,3276,240,3840};
static const int TGT[4]={3640,4032,1170,2340};
static int MAXG=10, SH=0, NSH=1;
static int msk[40], dep[40], na;
static long long nodes=0; static int sols=0;
static int shardctr=0;
static int istgt(int m){return m==TGT[0]||m==TGT[1]||m==TGT[2]||m==TGT[3];}
static int have(int m){for(int i=0;i<na;i++) if(msk[i]==m) return 1; return 0;}
static int nmiss(void){int c=0;for(int k=0;k<4;k++) if(!have(TGT[k])) c++; return c;}
static void report(void){
    sols++;
    printf("SOLUTION size %d:\n",na-4);
    for(int i=4;i<na;i++) printf("  g%d mask %d depth %d\n",i-4,msk[i],dep[i]);
    fflush(stdout);
}
static int allused(void){
    int use[40]; memset(use,0,sizeof(use));
    for(int i=4;i<na;i++){
        if(istgt(msk[i])) {use[i]=1; continue;}
        for(int j=i+1;j<na&&!use[i];j++)
            for(int k=0;k<j&&!use[i];k++)
                if(k!=i){ int x=msk[i],y=msk[k];
                    if((x&y)==msk[j]||(x|y)==msk[j]||(x^y)==msk[j]) use[i]=1; }
    }
    for(int i=4;i<na;i++) if(!use[i]) return 0;
    return 1;
}
static void dfs(int d,int lastm,int g){
    nodes++;
    if(g==MAXG){ if(nmiss()==0 && allused()) report(); return; }
    if(MAXG-g < nmiss()) return;
    for(int i=0;i<na;i++) for(int j=i+1;j<na;j++){
        int dd=(dep[i]>dep[j]?dep[i]:dep[j])+1;
        if(dd!=d) continue;
        int x=msk[i],y=msk[j];
        int v[3]={x&y,x|y,x^y};
        for(int t=0;t<3;t++){
            int m=v[t];
            if(m<=lastm) continue;
            if(m==x||m==y) continue;
            if(have(m)) continue;
            if(d==4 && !istgt(m)) continue;
            if(d==1 && g==0){ if(shardctr++ % NSH != SH) continue; }
            msk[na]=m; dep[na]=d; na++;
            dfs(d,m,g+1);
            na--;
        }
    }
    if(d<4) dfs(d+1,-1,g);
}
int main(int argc,char**argv){
    if(argc>1) MAXG=atoi(argv[1]);
    if(argc>3){ SH=atoi(argv[2]); NSH=atoi(argv[3]); }
    for(int i=0;i<4;i++){ msk[i]=L[i]; dep[i]=0; }
    na=4;
    dfs(1,-1,0);
    printf("budget %d shard %d/%d nodes %lld solutions %d\n",MAXG,SH,NSH,nodes,sols);
    return 0;
}
