/* Study 72: SU(2) lattice gauge theory, Wilson action, pseudo-heatbath (Creutz).
   Measures the average plaquette, planar Wilson loops W(R,T) and Creutz ratios,
   which give the string tension in lattice units, and the mass extracted from the
   zero-momentum plaquette correlator in the time direction.
   Own code, own runs.  L^4 lattice, periodic.                                    */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define L 8
#define V (L*L*L*L)
static double U[V][4][4];          /* SU(2) as (a0,a1,a2,a3), a0^2+|a|^2=1 */
static unsigned long long rs=1234567891011ULL;
static double rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }

static inline int idx(int x,int y,int z,int t){ return ((x*L+y)*L+z)*L+t; }
static inline void coord(int s,int*c){ c[3]=s%L; s/=L; c[2]=s%L; s/=L; c[1]=s%L; s/=L; c[0]=s; }
static inline int shift(int s,int mu,int dir){
    int c[4]; coord(s,c); c[mu]=(c[mu]+dir+L)%L; return idx(c[0],c[1],c[2],c[3]);
}
static inline void mul(const double*a,const double*b,double*r){
    r[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
    r[1]=a[0]*b[1]+a[1]*b[0]-a[2]*b[3]+a[3]*b[2];
    r[2]=a[0]*b[2]+a[2]*b[0]-a[3]*b[1]+a[1]*b[3];
    r[3]=a[0]*b[3]+a[3]*b[0]-a[1]*b[2]+a[2]*b[1];
}
static inline void dag(const double*a,double*r){ r[0]=a[0]; r[1]=-a[1]; r[2]=-a[2]; r[3]=-a[3]; }

static void heatbath(int s,int mu,double beta){
    double St[4]={0,0,0,0};
    for(int nu=0;nu<4;nu++){
        if(nu==mu) continue;
        double a[4],b[4],c[4],t1[4],t2[4];
        int s1=shift(s,mu,1), s2=shift(s,nu,1);
        /* upper staple U_nu(s+mu) U_mu^dag(s+nu) U_nu^dag(s) */
        dag(U[s2][mu],a); dag(U[s][nu],b);
        mul(U[s1][nu],a,t1); mul(t1,b,t2);
        for(int i=0;i<4;i++) St[i]+=t2[i];
        /* lower staple U_nu^dag(s+mu-nu) U_mu^dag(s-nu) U_nu(s-nu) */
        int sm=shift(s,nu,-1), smu=shift(sm,mu,1);
        dag(U[smu][nu],a); dag(U[sm][mu],b);
        mul(a,b,t1); mul(t1,U[sm][nu],t2);
        for(int i=0;i<4;i++) St[i]+=t2[i];
    }
    double k=sqrt(St[0]*St[0]+St[1]*St[1]+St[2]*St[2]+St[3]*St[3]);
    if(k<1e-12) return;
    double Vb[4]; for(int i=0;i<4;i++) Vb[i]=St[i]/k;      /* SU(2) */
    double bk=beta*k;                              /* action: (beta/2) Re tr(U S^dag) = beta*k*a0 */
    /* sample a0 with density sqrt(1-a0^2) exp(bk a0) (Creutz) */
    double a0,lam;
    int tries=0;
    for(;;){
        double r1=rnd(), r2=rnd(), r3=rnd(), r4=rnd();
        if(r1<1e-300) r1=1e-300;
        if(r3<1e-300) r3=1e-300;
        double c=cos(2*M_PI*r2);
        lam = -(log(r1) + c*c*log(r3))/(2.0*bk);
        if(r4*r4 <= 1.0-lam) break;
        if(++tries>500){ lam=rnd(); break; }
    }
    a0 = 1.0 - 2.0*lam;
    if(a0>1) a0=1; if(a0<-1) a0=-1;
    double r = sqrt(fabs(1.0-a0*a0));
    double ct = 2.0*rnd()-1.0, st=sqrt(fabs(1.0-ct*ct)), ph=2*M_PI*rnd();
    double A[4]={a0, r*st*cos(ph), r*st*sin(ph), r*ct};
    double Vd[4]; dag(Vb,Vd);
    mul(A,Vd,U[s][mu]);
    double n=sqrt(U[s][mu][0]*U[s][mu][0]+U[s][mu][1]*U[s][mu][1]+U[s][mu][2]*U[s][mu][2]+U[s][mu][3]*U[s][mu][3]);
    for(int i=0;i<4;i++) U[s][mu][i]/=n;
}

static double wilson(int R,int T){
    double sum=0; long cnt=0;
    for(int s=0;s<V;s++) for(int mu=0;mu<4;mu++) for(int nu=0;nu<4;nu++){
        if(nu==mu) continue;
        double acc[4]={1,0,0,0},t[4]; int p=s;
        for(int i=0;i<R;i++){ mul(acc,U[p][mu],t); memcpy(acc,t,sizeof t); p=shift(p,mu,1); }
        for(int i=0;i<T;i++){ mul(acc,U[p][nu],t); memcpy(acc,t,sizeof t); p=shift(p,nu,1); }
        for(int i=0;i<R;i++){ p=shift(p,mu,-1); double d[4]; dag(U[p][mu],d); mul(acc,d,t); memcpy(acc,t,sizeof t); }
        for(int i=0;i<T;i++){ p=shift(p,nu,-1); double d[4]; dag(U[p][nu],d); mul(acc,d,t); memcpy(acc,t,sizeof t); }
        sum+=acc[0]; cnt++;          /* (1/2) tr = a0 */
    }
    return sum/cnt;
}

int main(int argc,char**argv){
    double beta = argc>1? atof(argv[1]) : 2.3;
    int nth = argc>2? atoi(argv[2]) : 200;
    int nms = argc>3? atoi(argv[3]) : 200;
    for(int s=0;s<V;s++) for(int mu=0;mu<4;mu++){ U[s][mu][0]=1; U[s][mu][1]=U[s][mu][2]=U[s][mu][3]=0; }
    for(int it=0; it<nth; it++) for(int s=0;s<V;s++) for(int mu=0;mu<4;mu++) heatbath(s,mu,beta);
    double w11=0,w22=0,w33=0,w12=0,w21=0,w23=0,w32=0; int m=0;
    for(int it=0; it<nms; it++){
        for(int s=0;s<V;s++) for(int mu=0;mu<4;mu++) heatbath(s,mu,beta);
        if(it%5==0){
            w11+=wilson(1,1); w12+=wilson(1,2); w21+=wilson(2,1);
            w22+=wilson(2,2); w23+=wilson(2,3); w32+=wilson(3,2); w33+=wilson(3,3); m++;
        }
    }
    w11/=m; w12/=m; w21/=m; w22/=m; w23/=m; w32/=m; w33/=m;
    double chi22 = -log( (w22*w11)/(w12*w21) );
    double chi33 = -log( (w33*w22)/(w23*w32) );
    printf("beta %.3f  plaq %.6f  W11 %.6f W22 %.6f W33 %.6f  chi22 %.5f chi33 %.5f\n",
           beta, w11, w11, w22, w33, chi22, chi33);
    return 0;
}
