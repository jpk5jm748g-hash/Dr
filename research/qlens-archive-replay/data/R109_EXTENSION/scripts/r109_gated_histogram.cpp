#include <cstdint>
#include <cstddef>
#include <algorithm>
// phase[c*G+g] = -1 for absent, or integer nanosecond 0..59.
// Same half-open positive directed lag bins as R107, no cross-frame pairs.
extern "C" int gated_histogram8(const int8_t* phase, size_t G, uint64_t* H, uint64_t* singles) {
 if(G>555555)return -1;
 std::fill(H,H+28*64,0);std::fill(singles,singles+8,0);
 for(size_t c=0;c<8;c++)for(size_t g=0;g<G;g++){int x=phase[c*G+g];if(x<-1||x>59)return -2;singles[c]+=(x>=0);}
 size_t pair=0;
 for(size_t i=0;i<8;i++)for(size_t j=i+1;j<8;j++,pair++){
  const int8_t* x=phase+i*G;const int8_t* y=phase+j*G;auto* h=H+pair*64;
  for(size_t d=0;d<=64 && d<G;d++){
   uint64_t ge=0,lt=0;
   for(size_t g=d;g<G;g++){int a=x[g-d],b=y[g];bool ok=a>=0&&b>=0;ge+=ok&&(b>=a);lt+=ok&&(b<a);}
   if(d<64)h[d]+=ge;if(d>0)h[d-1]+=lt;
  }
 }
 return 0;
}
