#include <cstdint>
#include <algorithm>
#include <cstddef>
// Sorted arrays; positive directed delays, half-open bins [b*dt,(b+1)*dt).
// n*n must fit uint64_t; inputs/timestamp additions must fit int64_t.
extern "C" void histogram8(const int64_t* e, size_t n, int64_t dt, size_t B, uint64_t* H) {
  std::fill(H,H+28*B,uint64_t(0)); size_t pair=0;
  for(size_t i=0;i<8;i++) for(size_t j=i+1;j<8;j++,pair++) {
    const int64_t* x=e+i*n;const int64_t* z=e+j*n;auto* h=H+pair*B;
    size_t lo=0,hi=0;uint64_t K=0;int64_t span=int64_t(B)*dt;
    for(size_t a=0;a<n;a++){while(lo<n&&z[lo]<x[a])++lo;if(hi<lo)hi=lo;while(hi<n&&z[hi]<x[a]+span)++hi;K+=hi-lo;}
    // Event enumeration if sparse, bounded cumulative counting if dense.
    if(K<=uint64_t(B)*2*n) {
      lo=hi=0;for(size_t a=0;a<n;a++){while(lo<n&&z[lo]<x[a])++lo;if(hi<lo)hi=lo;while(hi<n&&z[hi]<x[a]+span)++hi;
        for(size_t b=lo;b<hi;b++)++h[(z[b]-x[a])/dt];}
    } else {
      uint64_t prev=0;
      for(size_t b=0;b<=B;b++){size_t q=0;uint64_t sum=0;int64_t t=int64_t(b)*dt;
        for(size_t a=0;a<n;a++){while(q<n&&z[q]<x[a]+t)++q;sum+=q;}
        if(b)h[b-1]=sum-prev;prev=sum;}
    }
  }
}
