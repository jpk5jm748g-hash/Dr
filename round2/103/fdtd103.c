/* 103: three-dimensional silica-air bus + ring Yee benchmark of the book (Sec. 53.1, Table 15), rebuilt from the
   printed specification, run at the resolution the round-1 dispersion analysis requires (dx <= 0.025 um).
   NUMERICAL EVIDENCE, NOT A PROOF.

   Scheme = the book's (179)-(180):  (h'-h)/dt = -C e - Sh (h'+h)/2 ;  Me (e'-e)/dt = C^T h' - Se (e+e')/2 - j,
   periodic cubic Yee grid, c = 1, units um.  Geometry (book): n = 1.46 in air; ring (sqrt(x^2+y^2)-R)^2+z^2 <= rc^2,
   R = 2.5, rc = 0.48; bus (y-yb)^2+z^2 <= rc^2 along x, yb = -R-2rc-g, g = 0.25; box 2*ceil(5/dx) x 2*ceil(6/dx) x
   2*ceil(2.5/dx) cells centred at the origin (gives the printed 40x48x20 and 50x60x26); materials sampled at the
   staggered edge centres; dt = 0.5 dx; T = 65; carrier lambda = 1.55; Gaussian envelope sd 4, centre 16; current
   Ey or Ez, spatial Gaussian at (x,y,z) = (-3.5, yb, 0); 1-um cubic-ramp electric+magnetic conductivity sponge on
   all six sides; observable  int_0^T int_disk |E|^2 dA dt  over the disk of radius 0.85 about the bus axis in the
   plane x = 3.5.  Not printed in the book (our choices, recorded in the output): source spatial sd SRC_SD (0.24),
   sponge peak SIG_MAX (sum of 1-D ramps, matched sigma_h = sigma, sigma_e = eps*sigma).

   usage: fdtd103 <dx> <ring 0|1> <pol y|z> <wall_budget_s> <ckpt_file> <out.json> [ledger 0|1]
   Resumes from ckpt_file if it exists; on budget exhaustion writes the checkpoint and exits with status 3. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef SINGLE
typedef float real;
#define PREC "single"
#else
typedef double real;
#define PREC "double"
#endif
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static double SRC_SD=0.24, SIG_MAX=24.0;
static const double NIDX=1.46, R0=2.5, RC=0.48, GAP=0.25, LAM=1.55, TEND=65.0, TC=16.0, TS=4.0, XS=-3.5, XP=3.5, RD=0.85;
static int nx,ny,nz; static double dx,dt,x0,y0_,z0,yb;
static size_t N;
#define ID(i,j,k) (((size_t)(i)*ny+(j))*nz+(k))
static double sig1(double d){ /* d = distance from the nearest face along one axis; ramp over 1 um */
  double u = 1.0 - d; if(u<=0) return 0; if(u>1) u=1; return SIG_MAX*u*u*u; }
static double facedist(double p,double lo,double L){ double a=p-lo, b=lo+L-p; return a<b?a:b; }
static int inside(double x,double y,double z,int ring){
  double r=sqrt(x*x+y*y)-R0; if(ring && r*r+z*z<=RC*RC) return 1;
  double q=y-yb; return q*q+z*z<=RC*RC; }
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: fdtd103 dx ring pol budget ckpt out.json [ledger]\n"); return 2; }
  dx=atof(argv[1]); int ring=atoi(argv[2]); char pol=argv[3][0]; double budget=atof(argv[4]); const char*ck=argv[5],*outf=argv[6];
  int ledger = argc>7 ? atoi(argv[7]) : 0;
  if(getenv("SRC_SD")) SRC_SD=atof(getenv("SRC_SD"));
  if(getenv("SIG_MAX")) SIG_MAX=atof(getenv("SIG_MAX"));
  double t0w=now();
  nx=2*(int)ceil(5.0/dx-1e-9); ny=2*(int)ceil(6.0/dx-1e-9); nz=2*(int)ceil(2.5/dx-1e-9);
  N=(size_t)nx*ny*nz; dt=0.5*dx; x0=-0.5*nx*dx; y0_=-0.5*ny*dx; z0=-0.5*nz*dx; yb=-R0-2*RC-GAP;
  long nsteps=lround(TEND/dt); double Lx=nx*dx,Ly=ny*dx,Lz=nz*dx, eps=NIDX*NIDX, w=2*M_PI/LAM;
  real *E[3],*H[3]; unsigned char *M[3];
  for(int c=0;c<3;c++){ E[c]=calloc(N,sizeof(real)); H[c]=calloc(N,sizeof(real)); M[c]=malloc(N); if(!E[c]||!H[c]||!M[c]){fprintf(stderr,"oom\n");return 2;} }
  /* 1-D sponge profiles at integer (I) and half-integer (Hf) positions */
  double *sxI=malloc(nx*8),*sxH=malloc(nx*8),*syI=malloc(ny*8),*syH=malloc(ny*8),*szI=malloc(nz*8),*szH=malloc(nz*8);
  for(int i=0;i<nx;i++){ sxI[i]=sig1(facedist(x0+i*dx,x0,Lx)); sxH[i]=sig1(facedist(x0+(i+.5)*dx,x0,Lx)); }
  for(int j=0;j<ny;j++){ syI[j]=sig1(facedist(y0_+j*dx,y0_,Ly)); syH[j]=sig1(facedist(y0_+(j+.5)*dx,y0_,Ly)); }
  for(int k=0;k<nz;k++){ szI[k]=sig1(facedist(z0+k*dx,z0,Lz)); szH[k]=sig1(facedist(z0+(k+.5)*dx,z0,Lz)); }
  long ndiel=0;
  #pragma omp parallel for reduction(+:ndiel)
  for(int i=0;i<nx;i++) for(int j=0;j<ny;j++) for(int k=0;k<nz;k++){ size_t p=ID(i,j,k); double x=x0+i*dx,y=y0_+j*dx,z=z0+k*dx;
    M[0][p]=inside(x+.5*dx,y,z,ring); M[1][p]=inside(x,y+.5*dx,z,ring); M[2][p]=inside(x,y,z+.5*dx,ring); ndiel+=M[0][p]+M[1][p]+M[2][p]; }
  /* source footprint (component pol) and probe sample lists */
  int sc = pol=='y'?1:2; size_t ns=0; double cut=4*SRC_SD;
  size_t cap=(size_t)(4.2*M_PI/3*pow(cut/dx+2,3))+64; size_t *sp=malloc(cap*sizeof(size_t)); double *sw=malloc(cap*8);
  for(int i=0;i<nx;i++){ double x=x0+i*dx; if(fabs(x-XS)>cut+dx) continue;
    for(int j=0;j<ny;j++){ double y=y0_+(j+(sc==1?.5:0))*dx; if(fabs(y-yb)>cut+dx) continue;
      for(int k=0;k<nz;k++){ double z=z0+(k+(sc==2?.5:0))*dx; double r2=(x-XS)*(x-XS)+(y-yb)*(y-yb)+z*z; if(r2>cut*cut) continue;
        if(ns>=cap){fprintf(stderr,"source cap\n");return 2;} sp[ns]=ID(i,j,k); sw[ns]=exp(-r2/(2*SRC_SD*SRC_SD)); ns++; } } }
  /* probe: plane x = XP, linear interpolation in x between the two nearest sample planes of each component */
  double fx[3]; int ix[3];
  for(int c=0;c<3;c++){ double off = c==0?.5:0; double s=(XP-x0)/dx-off; ix[c]=(int)floor(s); fx[c]=s-ix[c]; }
  size_t np_[3]={0,0,0}; size_t *pp[3]; for(int c=0;c<3;c++) pp[c]=malloc((size_t)ny*nz*sizeof(size_t));
  for(int c=0;c<3;c++) for(int j=0;j<ny;j++) for(int k=0;k<nz;k++){ double y=y0_+(j+(c==1?.5:0))*dx, z=z0+(k+(c==2?.5:0))*dx;
    if((y-yb)*(y-yb)+z*z<=RD*RD) pp[c][np_[c]++]=(size_t)j*nz+k; }
  long n0=0; double obs=0, work=0, loss=0, ledmax=0, U0=0; double Ufirst=0; double *seold=malloc((ns+1)*8);
  FILE*f=fopen(ck,"rb");
  if(f){ int hdr[3]; long st; double acc[6];
    if(fread(hdr,sizeof hdr,1,f)!=1||hdr[0]!=nx||hdr[1]!=ny||hdr[2]!=nz){fprintf(stderr,"checkpoint mismatch\n");return 2;}
    if(fread(&st,8,1,f)!=1||fread(acc,8,6,f)!=6){fprintf(stderr,"bad ckpt\n");return 2;}
    n0=st; obs=acc[0]; work=acc[1]; loss=acc[2]; ledmax=acc[3]; Ufirst=acc[4];
    for(int c=0;c<3;c++){ if(fread(E[c],sizeof(real),N,f)!=N||fread(H[c],sizeof(real),N,f)!=N){fprintf(stderr,"bad ckpt fields\n");return 2;} }
    fclose(f); fprintf(stderr,"resumed at step %ld of %ld\n",n0,nsteps); }
  double dV=dx*dx*dx;
  int stopped=0; long n;
  for(n=n0;n<nsteps;n++){
    if(((n-n0)&15)==0 && now()-t0w>budget){ stopped=1; break; }
    double eold=0,hold=0,cross_old=0; (void)Ufirst;
    if(ledger){ /* U(e,h) = (<e,Me e> + |h|^2 - dt <h, C e>)/2 */
      #pragma omp parallel for reduction(+:eold,hold,cross_old)
      for(int i=0;i<nx;i++){ int ip=(i+1)%nx; for(int j=0;j<ny;j++){ int jp=(j+1)%ny; for(int k=0;k<nz;k++){ int kp=(k+1)%nz; size_t p=ID(i,j,k);
        for(int c=0;c<3;c++){ double e=E[c][p]; eold+=(M[c][p]?eps:1.0)*e*e; hold+=(double)H[c][p]*H[c][p]; }
        double cx=(E[2][ID(i,jp,k)]-E[2][p]-E[1][ID(i,j,kp)]+E[1][p])/dx;
        double cy=(E[0][ID(i,j,kp)]-E[0][p]-E[2][ID(ip,j,k)]+E[2][p])/dx;
        double cz=(E[1][ID(ip,j,k)]-E[1][p]-E[0][ID(i,jp,k)]+E[0][p])/dx;
        cross_old+=H[0][p]*cx+H[1][p]*cy+H[2][p]*cz; } } }
      U0=0.5*dV*(eold+hold-dt*cross_old); if(n==0) Ufirst=U0;
    }
    /* H update: Hx at (i,j+.5,k+.5), Hy (i+.5,j,k+.5), Hz (i+.5,j+.5,k) */
    double hloss=0;
    #pragma omp parallel for reduction(+:hloss)
    for(int i=0;i<nx;i++){ int ip=(i+1)%nx; for(int j=0;j<ny;j++){ int jp=(j+1)%ny; for(int k=0;k<nz;k++){ int kp=(k+1)%nz; size_t p=ID(i,j,k);
      double cx=(E[2][ID(i,jp,k)]-E[2][p]-E[1][ID(i,j,kp)]+E[1][p])/dx;
      double cy=(E[0][ID(i,j,kp)]-E[0][p]-E[2][ID(ip,j,k)]+E[2][p])/dx;
      double cz=(E[1][ID(ip,j,k)]-E[1][p]-E[0][ID(i,jp,k)]+E[0][p])/dx;
      double s,a,b,hn;
      s=sxI[i]+syH[j]+szH[k]; a=1-.5*dt*s; b=1+.5*dt*s; hn=(a*H[0][p]-dt*cx)/b; if(ledger){double m=.5*(hn+H[0][p]); hloss+=s*m*m;} H[0][p]=hn;
      s=sxH[i]+syI[j]+szH[k]; a=1-.5*dt*s; b=1+.5*dt*s; hn=(a*H[1][p]-dt*cy)/b; if(ledger){double m=.5*(hn+H[1][p]); hloss+=s*m*m;} H[1][p]=hn;
      s=sxH[i]+syH[j]+szI[k]; a=1-.5*dt*s; b=1+.5*dt*s; hn=(a*H[2][p]-dt*cz)/b; if(ledger){double m=.5*(hn+H[2][p]); hloss+=s*m*m;} H[2][p]=hn; } } }
    /* E update with source J at t = (n+1/2) dt:  Me(e'-e)/dt = C^T h' - Se (e+e')/2 - j */
    double tj=(n+.5)*dt, env=exp(-0.5*((tj-TC)/TS)*((tj-TC)/TS))*sin(w*tj);
    for(size_t q=0;q<ns;q++) seold[q]=E[sc][sp[q]];
    double eloss=0;
    #pragma omp parallel for reduction(+:eloss)
    for(int i=0;i<nx;i++){ int im=(i+nx-1)%nx; for(int j=0;j<ny;j++){ int jm=(j+ny-1)%ny; for(int k=0;k<nz;k++){ int km=(k+nz-1)%nz; size_t p=ID(i,j,k);
      double cx=(H[2][p]-H[2][ID(i,jm,k)]-H[1][p]+H[1][ID(i,j,km)])/dx;
      double cy=(H[0][p]-H[0][ID(i,j,km)]-H[2][p]+H[2][ID(im,j,k)])/dx;
      double cz=(H[1][p]-H[1][ID(im,j,k)]-H[0][p]+H[0][ID(i,jm,k)])/dx;
      double ee,s,a,b,en;
      ee=M[0][p]?eps:1; s=ee*(sxH[i]+syI[j]+szI[k]); a=ee-.5*dt*s; b=ee+.5*dt*s; en=(a*E[0][p]+dt*cx)/b; if(ledger){double m=.5*(en+E[0][p]); eloss+=s*m*m;} E[0][p]=en;
      ee=M[1][p]?eps:1; s=ee*(sxI[i]+syH[j]+szI[k]); a=ee-.5*dt*s; b=ee+.5*dt*s; en=(a*E[1][p]+dt*cy)/b; if(ledger){double m=.5*(en+E[1][p]); eloss+=s*m*m;} E[1][p]=en;
      ee=M[2][p]?eps:1; s=ee*(sxI[i]+syI[j]+szH[k]); a=ee-.5*dt*s; b=ee+.5*dt*s; en=(a*E[2][p]+dt*cz)/b; if(ledger){double m=.5*(en+E[2][p]); eloss+=s*m*m;} E[2][p]=en; } } }
    /* source points: the same linear update with the -dt*j term, e' = e'_nosrc - dt*j/b; fix their loss term
       and record the source work <j, e_bar> (dV-weighted) */
    double jw=0;
    for(size_t q=0;q<ns;q++){ size_t p=sp[q]; int i=(int)(p/((size_t)ny*nz)), j=(int)((p/nz)%ny), k=(int)(p%nz);
      double ee=M[sc][p]?eps:1, s= sc==1? ee*(sxI[i]+syH[j]+szI[k]) : ee*(sxI[i]+syI[j]+szH[k]);
      double jv=env*sw[q], e0=seold[q], enn=E[sc][p], en=enn-dt*jv/(ee+.5*dt*s);
      E[sc][p]=(real)en; en=E[sc][p];
      double m0=.5*(enn+e0), m1=.5*(en+e0);
      if(ledger) eloss+=s*(m1*m1-m0*m0);
      jw+=jv*m1; }
    /* observable: int |E|^2 dA dt on the probe disk */
    double o=0;
    for(int c=0;c<3;c++){ int i0=((ix[c]%nx)+nx)%nx, i1=(i0+1)%nx; double fr=fx[c];
      for(size_t q=0;q<np_[c];q++){ size_t jk=pp[c][q]; double v=(1-fr)*E[c][(size_t)i0*ny*nz+jk]+fr*E[c][(size_t)i1*ny*nz+jk]; o+=v*v; } }
    obs+=o*dx*dx*dt; if(ledger) loss+=dt*dV*(hloss+eloss); work+=-dt*dV*jw;   /* work delivered by the source */
    if(ledger){ double e1=0,h1=0,c1=0;
      #pragma omp parallel for reduction(+:e1,h1,c1)
      for(int i=0;i<nx;i++){ int ip=(i+1)%nx; for(int j=0;j<ny;j++){ int jp=(j+1)%ny; for(int k=0;k<nz;k++){ int kp=(k+1)%nz; size_t p=ID(i,j,k);
        for(int c=0;c<3;c++){ double e=E[c][p]; e1+=(M[c][p]?eps:1.0)*e*e; h1+=(double)H[c][p]*H[c][p]; }
        double cx=(E[2][ID(i,jp,k)]-E[2][p]-E[1][ID(i,j,kp)]+E[1][p])/dx;
        double cy=(E[0][ID(i,j,kp)]-E[0][p]-E[2][ID(ip,j,k)]+E[2][p])/dx;
        double cz=(E[1][ID(ip,j,k)]-E[1][p]-E[0][ID(i,jp,k)]+E[0][p])/dx;
        c1+=H[0][p]*cx+H[1][p]*cy+H[2][p]*cz; } } }
      double U1=0.5*dV*(e1+h1-dt*c1);
      double defect=(U1-U0)+dt*dV*(hloss+eloss+jw);          /* (181): must vanish up to rounding */
      double sc_=fabs(work)>0?fabs(work):1e-300; if(fabs(defect)/sc_>ledmax) ledmax=fabs(defect)/sc_; }
    if(n%200==0) fprintf(stderr,"step %ld/%ld t=%.3f obs=%.6e %.0fs\n",n,nsteps,n*dt,obs,now()-t0w);
  }
  if(stopped){ FILE*g=fopen(ck,"wb"); int hdr[3]={nx,ny,nz}; double acc[6]={obs,work,loss,ledmax,Ufirst,0};
    fwrite(hdr,sizeof hdr,1,g); fwrite(&n,8,1,g); fwrite(acc,8,6,g);
    for(int c=0;c<3;c++){ fwrite(E[c],sizeof(real),N,g); fwrite(H[c],sizeof(real),N,g); } fclose(g);
    fprintf(stderr,"checkpoint at step %ld of %ld (%.1f%%), %.0fs\n",n,nsteps,100.0*n/nsteps,now()-t0w); return 3; }
  double efin=0,hfin=0;
  #pragma omp parallel for reduction(+:efin,hfin)
  for(size_t p=0;p<N;p++) for(int c=0;c<3;c++){ double e=E[c][p]; efin+=(M[c][p]?eps:1.0)*e*e; hfin+=(double)H[c][p]*H[c][p]; }
  int nth=1;
#ifdef _OPENMP
  nth=omp_get_max_threads();
#endif
  FILE*o=fopen(outf,"w");
  fprintf(o,"{\"item\":\"103\",\"label\":\"numerical evidence, not a proof\",\"dx\":%.6g,\"grid\":[%d,%d,%d],\"steps\":%ld,\"ring\":%d,\"pol\":\"E%c\","
            "\"observable\":%.12e,\"final_energy\":%.6e,\"precision\":\"%s\",\"src_sd\":%g,\"sig_max\":%g,\"dielectric_samples\":%ld,"
            "\"source_work\":%.9e,\"sponge_loss\":%.9e,\"ledger_max_rel_defect\":%.3e,\"ledger\":%d,\"source_points\":%zu,\"probe_samples\":[%zu,%zu,%zu],\"threads\":%d,\"seconds_last_chunk\":%.1f}\n",
          dx,nx,ny,nz,nsteps,ring,pol,obs,0.5*dV*(efin+hfin),PREC,SRC_SD,SIG_MAX,ndiel,work,loss,ledmax,ledger,ns,np_[0],np_[1],np_[2],nth,now()-t0w);
  fclose(o); remove(ck);
  fprintf(stderr,"done: observable %.9e\n",obs);
  return 0;
}
