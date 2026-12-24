/* Full-delay nonlinear white-torque twisted/ring clock model of R21 (Eq. (1), p.10350, with the
   R21 receiver line noise), Euler-Maruyama exactly as the R21 sample-path code, dt = 1 ps.
   Torque-noise intensity scaled by s (q -> s q); all other noises at their 300 K values.
   Outputs stable-well occupancy, well-to-well transitions (slips) and lifted-phase increment
   variances at several lags. Numerical estimates only (no SDE error certificate).
   usage: slip s twist(0/1) seed wall_seconds out.json                                     */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
static uint64_t st[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=rotl(st[1]*5,7)*9,t=st[1]<<17;st[2]^=st[0];st[3]^=st[1];st[1]^=st[2];st[0]^=st[3];st[2]^=t;st[3]=rotl(st[3],45);return r;}
static inline double u01(void){return ((nxt()>>11)+0.5)*(1.0/9007199254740992.0);}
static int have=0; static double spare;
static inline double gauss(void){ if(have){have=0;return spare;} double u=u01(),v=u01(),r=sqrt(-2*log(u)); spare=r*sin(2*M_PI*v); have=1; return r*cos(2*M_PI*v);}
static double wrap(double x){ x=fmod(x+M_PI,2*M_PI); if(x<0)x+=2*M_PI; return x-M_PI;}
#define NL 6
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  double s=atof(argv[1]); int tw=atoi(argv[2]); uint64_t seed=strtoull(argv[3],0,10); double wall=atof(argv[4]);
  uint64_t z0=seed*0x9E3779B97F4A7C15ULL+12345; for(int i=0;i<4;i++){z0+=0x9E3779B97F4A7C15ULL;uint64_t z=z0;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;st[i]=z^(z>>31);}
  /* constants (R19/R20/R21 modules) */
  const double S[2]={1.2e-3,0.4e-3}, NN_[2]={0.15e-3,0.8e-3}, W[2]={6283185.307179586,12566370.614359172};
  const double Fr[2]={0.9340337658332933,0.7797268365713081}, Fi[2]={-0.2482230652388491,-0.41443081075350646};
  const double Bv=23642876.330796603, KB=1.380649e-23, TEMP=300., R=1e5, GV=1.;
  const double sigN=0.00029952989662807114, tr=5e-12, G=803199292.534444, tau=1.5e-10, delay=8e-12;
  double q=(tw?47563.485728053456:380507.88582442765)*s; double a=tw?-M_PI/3:0.;
  const double dt=1e-12; int dl=(int)lround(delay/dt);
  double Bm[3][3]={{1,0,-1},{-1,1,0},{0,-1,1}};
  /* static Gaussian harmonic amplitudes per edge: z = sum Re(e^{iwt} zz), est = sum Re(e^{iwt} F (zz + N c)) */
  double zr[2][3],zi[2][3],yr[2][3],yi[2][3];
  for(int n=0;n<2;n++)for(int e=0;e<3;e++){double a0=gauss(),a1=gauss(),c0=gauss(),c1=gauss();
    zr[n][e]=S[n]*a0; zi[n][e]=-S[n]*a1; double tr_=zr[n][e]+NN_[n]*c0, ti_=zi[n][e]-NN_[n]*c1;
    yr[n][e]=Fr[n]*tr_-Fi[n]*ti_; yi[n][e]=Fr[n]*ti_+Fi[n]*tr_;}
  double sV=sqrt(KB*TEMP*R*Bv), dV=exp(-Bv*dt), iV=sV*sqrt(-expm1(-2*Bv*dt));
  double dN=exp(-dt/tr), iN=sigN*sqrt(-expm1(-2*dt/tr)), dec=exp(-dt/tr);
  double V[3],Nz[3]; for(int e=0;e<3;e++){V[e]=sV*gauss(); Nz[e]=sigN*gauss();}
  double x[3]={0,0,0},v[3]={0,0,0},filt[3]={0,0,0}; double buf[64][3]={{0}};
  double sa=sin(a), sq_=sqrt(q*dt)/tau;
  /* wells: stable locks c with 3c = 3a mod 2pi and cos c > 0 */
  double cw[3]; int nw=0; for(int k=-1;k<=1;k++){double c=wrap(a+2*M_PI*k/3); if(cos(c)>0) cw[nw++]=c;}
  const double rw=0.5; double occ[3]={0,0,0}, outside=0; long trans=0; int last=-1;
  /* lifted increments: sample every 10 ns into ring buffer of 2^14 (164 us) */
  const long samp=10000; enum{RB=16384}; static double hist[RB][3]; long ns=0;
  long lags[NL]={1,10,100,1000,10000,16000}; double s2[NL]={0},s1c[NL]={0}; long cnt[NL]={0};
  double ph[2],dph_c[2],dph_s[2]; for(int n=0;n<2;n++){dph_c[n]=cos(W[n]*dt);dph_s[n]=sin(W[n]*dt);}
  double cr[2]={1,1},ci[2]={0,0}; /* e^{iwt} by rotation, renormalised */
  time_t t0=time(0), tl=t0; long step=0; FILE*f;
  for(;;step++){
    if((step&((1<<22)-1))==0){ time_t now=time(0); int fin=difftime(now,t0)>=wall;
      if(fin||difftime(now,tl)>=30){ tl=now; f=fopen(argv[5],"w");
        fprintf(f,"{\"s\":%g,\"twist\":%d,\"seed\":%llu,\"steps\":%ld,\"sim_time_s\":%.6e,\"wells\":%d,\"occ\":[%.10e,%.10e,%.10e],\"outside\":%.10e,\"transitions\":%ld,\"lags_ns\":[",
          s,tw,(unsigned long long)seed,step,step*dt,nw,occ[0]*dt,occ[1]*dt,occ[2]*dt,outside*dt,trans);
        for(int l=0;l<NL;l++)fprintf(f,"%s%ld",l?",":"",lags[l]*10); fprintf(f,"],\"incr_sq_sum\":[");
        for(int l=0;l<NL;l++)fprintf(f,"%s%.10e",l?",":"",s2[l]); fprintf(f,"],\"incr_count\":[");
        for(int l=0;l<NL;l++)fprintf(f,"%s%ld",l?",":"",cnt[l]); fprintf(f,"],\"final\":%s}\n",fin?"true":"false"); fclose(f);
        if(fin) break; }
      for(int n=0;n<2;n++){double r=sqrt(cr[n]*cr[n]+ci[n]*ci[n]);cr[n]/=r;ci[n]/=r;}
    }
    double e_[3],ph_[3];
    for(int e=0;e<3;e++){
      double z=0,est=0; for(int n=0;n<2;n++){z+=cr[n]*zr[n][e]-ci[n]*zi[n][e]; est+=cr[n]*yr[n][e]-ci[n]*yi[n][e];}
      e_[e]=(1+z)*(1-est-GV*V[e])-1;
      double y=Bm[0][e]*x[0]+Bm[1][e]*x[1]+Bm[2][e]*x[2]; ph_[e]=a+y;
      buf[step%(dl+1)][e]=sin(a+y)-sa;}
    double del[3]; for(int e=0;e<3;e++) del[e]= step>=dl? buf[(step-dl)%(dl+1)][e]:0.;
    double u[3],w3[3]; for(int e=0;e<3;e++){u[e]=(1+e_[e])*(filt[e]+sa+Nz[e]); w3[e]=gauss();}
    for(int i=0;i<3;i++){double torque=G*(Bm[i][0]*u[0]+Bm[i][1]*u[1]+Bm[i][2]*u[2]);
      double kick=sq_*(Bm[i][0]*w3[0]+Bm[i][1]*w3[1]+Bm[i][2]*w3[2]);
      v[i]+=(-v[i]-torque)*dt/tau+kick;}
    double mx=0,mv=0; for(int i=0;i<3;i++){x[i]+=v[i]*dt;} for(int i=0;i<3;i++){mx+=x[i];mv+=v[i];}
    for(int i=0;i<3;i++){x[i]-=mx/3;v[i]-=mv/3;}
    for(int e=0;e<3;e++){filt[e]=dec*filt[e]+(1-dec)*del[e]; V[e]=dV*V[e]+iV*gauss(); Nz[e]=dN*Nz[e]+iN*gauss();}
    for(int n=0;n<2;n++){double c=cr[n]*dph_c[n]-ci[n]*dph_s[n]; ci[n]=cr[n]*dph_s[n]+ci[n]*dph_c[n]; cr[n]=c;}
    /* well classification */
    int wi=-1; for(int k=0;k<nw;k++){double m=0;for(int e=0;e<3;e++){double d=fabs(wrap(ph_[e]-cw[k]));if(d>m)m=d;} if(m<rw){wi=k;break;}}
    if(wi<0) outside+=1; else { occ[wi]+=1; if(last>=0&&wi!=last) trans++; last=wi; }
    /* lifted increments: a slip inside one well (winding change) shows here even when wi is unchanged */
    if(step%samp==0){ long k=ns%RB; for(int i=0;i<3;i++)hist[k][i]=x[i];
      for(int l=0;l<NL;l++) if(ns>=lags[l]){ long j=(ns-lags[l])%RB; double d2=0; for(int i=0;i<3;i++){double d=x[i]-hist[j][i]; d2+=d*d;} s2[l]+=d2; cnt[l]++; }
      ns++; }
  }
  return 0;
}
