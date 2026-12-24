// Item 231 (and the same for the base optimum): a common contraction box entered within 70 idle years.
#include "cov.h"
typedef Du<double,6> D;
template<class T> void idle(const T*u,T*o,T*mg){ // (k1,k2,B1,B2,R,J) divided by m^2 for the four stocks
 T e=C<T>(967,80)-C<T>(101,400)*(u[2]+u[3]+u[3]),D0=C<T>(5,4)*u[0]+C<T>(3,2)*u[1],r=e/D0,q=sqrt(D0/e);
 T I1=C<T>(159,20)+C<T>(101,100)*u[2]+r*u[0],I2=C<T>(237,20)+C<T>(101,100)*u[3]+r*u[1],b1=C<T>(3,100)*I1,b2=I2/T(25),M=C<T>(101,100)*(u[2]+u[3]),G=C<T>(1,5)+b1+b2-M;
 o[0]=C<T>(3,4)*u[0]+I1/T(8)*q;o[1]=C<T>(3,4)*u[1]+I2/T(10)*q;o[2]=b1;o[3]=b2;o[4]=C<T>(9,10)*u[4]+(I1/T(16)+I2/T(20)+G/T(4))*q;o[5]=C<T>(4,5)*u[5]+G*q/T(2);
 if(mg){T Qn=T(2)*r*(u[0]+u[1]);mg[0]=G;mg[1]=T(32)-I1;mg[2]=T(24)-I2;mg[3]=C<T>(13,50)*Qn-b1-b2;mg[4]=C<T>(9,4)*Qn+C<T>(2,5)+M+b1+b2;}} // mg[4]: payments; capacity is 7R m^2/5
int main(int c,char**v){scores(v[1]);const double w[6]={6,6,1,1,20,12};double x[6]={12,12,.4,.67,20,3};
 for(int k=0;k<4000;k++){I a[6],b[6];for(int i=0;i<6;i++)a[i]=I::pt(x[i]);idle<I>(a,b,0);for(int i=0;i<6;i++)x[i]=b[i].mid();}
 D a[6],b[6],g[5];const double rad=1e-3;for(int i=0;i<6;i++){a[i]=D(I(dn(x[i]-rad*w[i]),up(x[i]+rad*w[i])));a[i].g[i]=I(1);}idle<D>(a,b,g);double rho=0;for(int i=0;i<6;i++){double s=0;for(int j=0;j<6;j++)s=up(s+up(std::max(-b[i].g[j].l,b[i].g[j].h)*w[j]));rho=std::max(rho,up(s/w[i]));}
 I p[6],q[6];for(int i=0;i<6;i++)p[i]=I::pt(x[i]);idle<I>(p,q,0);double res=0;for(int i=0;i<6;i++)res=std::max(res,std::max(fabs(up(q[i].h-x[i])),fabs(dn(q[i].l-x[i])))/w[i]);
 printf("derivative bound %.6f, centre residual %.2e, box is mapped into itself %d\n",rho,res,res*1.000001<=(1-rho)*rad);printf("centre");for(double y:x)printf(" %.9g",y);puts("");
 V5 A5=wsc(PA);M5 m1{1,1,1,1,1};Ref R=ref(m1,A5,I(0),I(0));
 for(int k=0;k<2;k++){I u[5];const ll d[5]={1,303,561,905,1224};for(int i=0;i<5;i++)u[i]=k?R.u[i]:C<I>(d[i],1000);int worst=0;bool ok=true;double ml=1e9;const int S=2;
  for(int b=0;b<(1<<4);b++){St<I> s=init<I>(),n;for(int t=0;t<5;t++){I z(C<I>(19,20).l,C<I>(21,20).h);if(t){if(b>>(t-1)&1)z.l=1;else z.h=1;}step<I>(s,u[t],C<I>(A5[t],WW),z,&n);s=n;}
   I m2=s.r*s.r*s.K,U[6]={s.K*s.x/m2,s.K*(I(1)-s.x)/m2,s.B1,s.B2,s.Rr/m2,s.J/m2};int y=0;for(;y<=200;y++){bool in=true;for(int i=0;i<6;i++)in&=U[i].l>=x[i]-rad*w[i]&&U[i].h<=x[i]+rad*w[i];if(in)break;
     D V[6],W[6],g[5];I cc[6],fc[6];for(int i=0;i<6;i++){V[i]=D(U[i]);V[i].g[i]=I(1);cc[i]=I::pt(U[i].mid());}idle<D>(V,W,g);idle<I>(cc,fc,0);for(int i=0;i<4;i++){ok&=g[i].v.l>0;ml=std::min(ml,g[i].v.l);}I st=C<I>(7,5)*U[4]*m2-g[4].v;ok&=st.l>0;
     for(int i=0;i<6;i++){I z=fc[i];for(int j=0;j<6;j++)z=z+W[i].g[j]*(U[j]-cc[j]);U[i]=cap(z,W[i].v);}}
   I st=C<I>(7,5)*I(x[4]-rad*w[4],x[4]+rad*w[4])*m2-g[4].v;ok&=st.l>0;worst=std::max(worst,y);}
  printf("%s: 16 shock boxes, every condition on the way %d, box entered after at most %d idle years (least margin %.4f)\n",k?"base optimum":"rational schedule",ok,worst,ml);}
}
