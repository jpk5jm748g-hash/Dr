// Theorem 50.6: the gap between the worst-law and the best-law cost frontiers.
#include "cov.h"
static const M5 m1{1,1,1,1,1},m0{0,1,1,1,1};
typedef Iv<Q> J; static J pq(Q x){return J::pt(x);}
int main(int c,char**v){scores(v[1]);V5 A5=wsc(PA),B5=wsc(PB);
 auto f4=[&](Q a){J h=C<J>(1,2),z=C<J>(19,20);St<J> p=init<J>(),n;step<J>(p,pq(a),h,z,&n);p=n;step<J>(p,pq(2),h,z,&n);p=n;step<J>(p,J(0),J(0),z,&n);p=n;return step<J>(p,J(0),J(0),z,0);};
 Q a=1.1,b=1.3;for(int i=0;i<110;i++){Q m=(a+b)/2;J r=f4(m);if(r.h<0)a=m;else if(r.l>0)b=m;else break;}
 J es=(J(a,b)+C<J>(2,1))/C<J>(3,1);printf("eps_s in [%s, %s]\n",qs(es.l,20).c_str(),qs(es.h,20).c_str());
 auto g5=[&](Q z){St<J> p=init<J>(),n;for(int t=0;t<5;t++){J u=t==0?J(0):t<4?es:pq(z);J r=step<J>(p,u,C<J>(B5[t],WW),C<J>(19,20),&n);p=n;if(t==4)return r;}return J(0);};
 Q l=.9,h=1.2;for(int i=0;i<110;i++){Q m=(l+h)/2;J r=g5(m);if(r.h<0)l=m;else if(r.l>0)h=m;else break;}
 J D=(J(l,h)-es)/C<J>(2,1);printf("z(eps_s) in [%s, %s]\ngap     in [%s, %s]\n",qs(l,20).c_str(),qs(h,20).c_str(),qs(D.l,20).c_str(),qs(D.h,20).c_str());
 double es_=(double)es.l,mn=1e9,mx=-1e9;bool ok=true;int n=0;
 for(double x=.8655;x<1.0685;x+=1./4096,n++){double y=x+1./4096;Ref r=ref(m0,B5,I(x,y),I(0));double zl_=std::max(0.,r.lo-3*y),zh=r.hi-3*x; // enclosure of the last dose from the cost sum
  typedef Du<double,2> T;St<T> p=init<T>(),q;T G(0);for(int t=0;t<5;t++){T u(0);if(t&&t<4){u=T(I(x,y));u.g[0]=I(1);}if(t==4){u=T(I(zl_,zh));u.g[1]=I(1);}G=step<T>(p,u,T(C<I>(B5[t],WW)),T(zl()),&q);p=q;}
  if(!(G.g[1].l>0)){ok=false;break;}I s=I(0)-G.g[0]/G.g[1];mn=std::min(mn,s.l);mx=std::max(mx,s.h);ok&=r.ok&&s.h<0&&s.l>-2;}
 printf("dose response z'(e) in [%.4f, %.4f] on %d cells, between -2 and 0: %d\n",mn,mx,n,ok);
 double w=1e9;n=0;for(double x=.52;x<.8661;x+=1./512,n++){double y=x+1./512;Ref r=ref(m0,B5,I::pt(x),I(0)),s=ref(m1,A5,I::pt(x),I::pt(x));double V=std::min(r.lo,s.ok?s.lo:1e9)/2,W=2*y;Ref k=ref(m0,V5{1,1,1,1,1},I::pt(y),I(0),2);W=std::min(W,k.ok?k.hi/2:1e9);w=std::min(w,V-W);}
 printf("gap at least %.4f on [.52,.8661] (%d cells)\n",w,n);
 {Ref r=ref(m0,V5{1,1,1,1,1},I::pt(.52),I(0),2),B=ref(m0,B5,I::pt(1e-9),I(0)),A=ref(m1,A5,I::pt(1e-9),I(0));printf("gap at least %.4f below .52\n",std::min(A.lo,B.lo)/2-r.hi/2);
double g=0;for(double x=1./64;x<.8;x+=1./64){double y=x+1./64;Ref q=ref(m0,V5{1,1,1,1,1},I::pt(x-1./64+1e-9),I(0),2),B1=ref(m0,B5,I::pt(y),I(0));double W=std::min(q.ok?q.lo/2:1e9,1e9);W=std::min(W,2*std::max(x-1./64,.5));g=std::max(g,B1.hi/2-W);}
 printf("gap at most %.4f up to .8, %.4f on [.8,1.0685], at most e/2 beyond\n",g,1+(3*1.0685+1.13)/2-(1+2*.8));}
}
