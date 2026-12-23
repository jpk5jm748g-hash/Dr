#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static const double jj=1.0/2000, vv=1.0/2000, dd=0.1, uu=551.0/500, bb=1.0, cc=9.0, rr=1.0/1000;
static const int NUx[8]={1,-1,0,0,1,-1,-1,1};
static const int NUy[8]={0,0,1,-1,1,-1,1,-1};
static inline void rates(double x,double y,double*l){
  l[0]=jj+uu*x; l[1]=dd*x+bb*x*x; l[2]=jj+uu*y; l[3]=dd*y+bb*y*y;
  l[4]=vv; l[5]=cc*x*y; l[6]=rr*x; l[7]=rr*y;
}
static inline double Hp(const double*l,double px,double py){
  double H=0; for(int k=0;k<8;k++) H+=l[k]*(exp(px*NUx[k]+py*NUy[k])-1.0); return H;
}
/* theta(z,w)=sup{p.w : H<=0}: maximise over p=a*u+b*t, inner minimisation over b */
static double theta(double x,double y,double wx,double wy){
  double nw=sqrt(wx*wx+wy*wy); if(nw<1e-18) return 0.0;
  double ux=wx/nw, uy=wy/nw, tx=-uy, ty=ux, l[8]; rates(x,y,l);
  double lo=0.0, hi=1.0;
  for(int it=0; it<400; it++){
    /* minimise H over b for a=hi */
    double b=0.0;
    for(int s=0;s<80;s++){
      double px=hi*ux+b*tx, py=hi*uy+b*ty, g=0, h=0;
      for(int k=0;k<8;k++){ double e=l[k]*exp(px*NUx[k]+py*NUy[k]);
        double dk=NUx[k]*tx+NUy[k]*ty; g+=e*dk; h+=e*dk*dk; }
      if(h<1e-300) break; double st=g/h; if(st>2)st=2; if(st<-2)st=-2; b-=st;
      if(fabs(st)<1e-15) break;
    }
    double px=hi*ux+b*tx, py=hi*uy+b*ty;
    if(Hp(l,px,py)>0) break; hi*=2.0; if(hi>1e4) break;
  }
  for(int it=0; it<100; it++){
    double mid=0.5*(lo+hi), b=0.0;
    for(int s=0;s<80;s++){
      double px=mid*ux+b*tx, py=mid*uy+b*ty, g=0, h=0;
      for(int k=0;k<8;k++){ double e=l[k]*exp(px*NUx[k]+py*NUy[k]);
        double dk=NUx[k]*tx+NUy[k]*ty; g+=e*dk; h+=e*dk*dk; }
      if(h<1e-300) break; double st=g/h; if(st>2)st=2; if(st<-2)st=-2; b-=st;
      if(fabs(st)<1e-15) break;
    }
    double px=mid*ux+b*tx, py=mid*uy+b*ty;
    if(Hp(l,px,py)<=0) lo=mid; else hi=mid;
  }
  return 0.5*(lo+hi)*nw;
}
typedef struct{double k; int v;} Node;
static Node*hp; static int hn;
static void push(double k,int v){int i=hn++; hp[i].k=k;hp[i].v=v;
  while(i>0){int p=(i-1)/2; if(hp[p].k<=hp[i].k)break; Node t=hp[p];hp[p]=hp[i];hp[i]=t;i=p;} }
static Node pop(void){Node r=hp[0]; hp[0]=hp[--hn]; int i=0;
  for(;;){int a=2*i+1,b=a+1,m=i; if(a<hn&&hp[a].k<hp[m].k)m=a; if(b<hn&&hp[b].k<hp[m].k)m=b;
    if(m==i)break; Node t=hp[m];hp[m]=hp[i];hp[i]=t;i=m;} return r; }
int main(int argc,char**argv){
  int N=atoi(argv[1]); double X=atof(argv[2]);   /* grid N+1 points on [0,X] each axis */
  double zx=atof(argv[3]), zy=atof(argv[4]);
  int n=N+1; double h=X/N; int tot=n*n;
  double*D=malloc(sizeof(double)*tot); char*done=calloc(tot,1);
  hp=malloc(sizeof(Node)*(size_t)tot*40); hn=0;
  for(int i=0;i<tot;i++) D[i]=1e300;
  int si=(int)lround(zx/h), sj=(int)lround(zy/h);
  D[si*n+sj]=0; push(0,si*n+sj);
  int S[]= {1,0, -1,0, 0,1, 0,-1, 1,1, 1,-1, -1,1, -1,-1,
            2,1, 2,-1, -2,1, -2,-1, 1,2, 1,-2, -1,2, -1,-2,
            3,1,3,-1,-3,1,-3,-1,1,3,1,-3,-1,3,-1,-3, 3,2,3,-2,-3,2,-3,-2,2,3,2,-3,-2,3,-2,-3};
  int NS=sizeof(S)/sizeof(int)/2;
  while(hn){
    Node q=pop(); int v=q.v; if(done[v]) continue; done[v]=1;
    int i=v/n, k=v%n; double x=i*h, y=k*h;
    for(int s=0;s<NS;s++){
      int di=S[2*s], dk=S[2*s+1], i2=i+di, k2=k+dk;
      if(i2<0||i2>=n||k2<0||k2>=n) continue;
      int w=i2*n+k2; if(done[w]) continue;
      double wx=di*h, wy=dk*h;
      double c=theta(x+0.5*wx, y+0.5*wy, wx, wy);
      double nd=D[v]+c;
      if(nd<D[w]){ D[w]=nd; push(nd,w); }
    }
  }
  FILE*f=fopen(argv[5],"wb"); fwrite(D,sizeof(double),tot,f); fclose(f);
  double best=1e300; for(int i=1;i<n;i++) if(D[i*n+i]<best) best=D[i*n+i];
  fprintf(stderr,"diag min %.9f\n",best);
  return 0;
}
