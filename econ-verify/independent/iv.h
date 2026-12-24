// Outward-rounded interval arithmetic and forward derivatives, written for this check only.
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <quadmath.h>
typedef __float128 Q; typedef long long ll;
struct Bad{};                       // thrown when a sign needed for division or a root is not certified
inline double ab(double x){return fabs(x);} inline Q ab(Q x){return fabsq(x);}
inline double sq_(double x){return sqrt(x);} inline Q sq_(Q x){return sqrtq(x);}
template<class R> struct Ep; template<> struct Ep<double>{static double e(){return 4.5e-16;} static double t(){return 1e-300;}};
template<> struct Ep<Q>{static Q e(){return 4.0e-34Q;} static Q t(){return 1e-4000Q;}};
// One rounded operation errs by at most half a unit in the last place; two units are removed.
template<class R> inline R dn(R x){return x-ab(x)*Ep<R>::e()-Ep<R>::t();}
template<class R> inline R up(R x){return x+ab(x)*Ep<R>::e()+Ep<R>::t();}
template<class R> struct Iv{R l,h; Iv():l(0),h(0){} Iv(int n):l(n),h(n){} Iv(R a,R b):l(a),h(b){}
 static Iv pt(R a){return Iv(a,a);} R w()const{return h-l;} R mid()const{return (l+h)/2;}};
#define TI template<class R> inline Iv<R>
// a floating-point sum is zero only when the exact sum is zero
template<class R> inline R d0(R x){return x==0?x:dn(x);} template<class R> inline R u0(R x){return x==0?x:up(x);}
TI operator+(Iv<R> a,Iv<R> b){return {d0(a.l+b.l),u0(a.h+b.h)};}
TI operator-(Iv<R> a,Iv<R> b){return {d0(a.l-b.h),u0(a.h-b.l)};}
TI operator-(Iv<R> a){return {-a.h,-a.l};}
TI operator*(Iv<R> a,Iv<R> b){if((a.l==0&&a.h==0)||(b.l==0&&b.h==0))return {R(0),R(0)};if(a.l>=0&&b.l>=0)return {std::max(R(0),dn(a.l*b.l)),up(a.h*b.h)};
 R p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;return {dn(std::min(std::min(p,q),std::min(r,s))),up(std::max(std::max(p,q),std::max(r,s)))};}
TI operator/(Iv<R> a,Iv<R> b){if(!(b.l>0))throw Bad();if(a.l>=0)return {std::max(R(0),dn(a.l/b.h)),a.h==0?R(0):up(a.h/b.l)};return {dn(a.l>=0?a.l/b.h:a.l/b.l),up(a.h>=0?a.h/b.l:a.h/b.h)};}
TI sqrt(Iv<R> a){if(!(a.l>=0))throw Bad();return {std::max(R(0),dn(sq_(a.l))),up(sq_(a.h))};}
TI cap(Iv<R> a,Iv<R> b){return {std::max(a.l,b.l),std::min(a.h,b.h)};}
TI hull(Iv<R> a,Iv<R> b){return {std::min(a.l,b.l),std::max(a.h,b.h)};}
template<class R> inline Iv<R> fr(ll p,ll q){return Iv<R>::pt((R)p)/Iv<R>::pt((R)q);}
template<class R,int N> struct Du{Iv<R> v,g[N]; Du(){} Du(int n):v(n){} Du(Iv<R> a):v(a){}};
#define TD template<class R,int N> inline Du<R,N>
TD operator+(const Du<R,N>&a,const Du<R,N>&b){Du<R,N> c(a.v+b.v);for(int i=0;i<N;i++)c.g[i]=a.g[i]+b.g[i];return c;}
TD operator-(const Du<R,N>&a,const Du<R,N>&b){Du<R,N> c(a.v-b.v);for(int i=0;i<N;i++)c.g[i]=a.g[i]-b.g[i];return c;}
TD operator*(const Du<R,N>&a,const Du<R,N>&b){Du<R,N> c(a.v*b.v);for(int i=0;i<N;i++)c.g[i]=a.g[i]*b.v+a.v*b.g[i];return c;}
TD operator/(const Du<R,N>&a,const Du<R,N>&b){Du<R,N> c(a.v/b.v);for(int i=0;i<N;i++)c.g[i]=(a.g[i]-c.v*b.g[i])/b.v;return c;}
TD sqrt(const Du<R,N>&a){Du<R,N> c(sqrt(a.v));Iv<R> t=c.v+c.v;for(int i=0;i<N;i++)c.g[i]=a.g[i]/t;return c;}
template<class R> inline Iv<R>& val(Iv<R>&a){return a;} template<class R,int N> inline Iv<R>& val(Du<R,N>&a){return a.v;}
template<class T> struct Ba; template<class R> struct Ba<Iv<R>>{typedef R r;}; template<class R,int N> struct Ba<Du<R,N>>{typedef R r;};
template<class T> inline T C(ll p,ll q=1){return T(fr<typename Ba<T>::r>(p,q));}
