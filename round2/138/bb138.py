# Rigorous lower bound for min over hidden params of the hidden-bit Bayes error (paper 138, Thm 54 model).
# p-interval endpoints from exact rational Phi enclosures (Phi_enc), biconcavity => vertices.
import numpy as np, itertools, sys, math
from fractions import Fraction as F
from functools import lru_cache
# --- rigorous Phi enclosure at rational points via alternating erf series ---
PI_LO=F(314159265358979,10**14); PI_HI=F(314159265358980,10**14)
def sqrt_enc(a,lo=True):
    # rational bound for sqrt(a): Newton from float then verify
    s=F(math.sqrt(float(a))).limit_denominator(10**18)
    # adjust
    eps=F(1,10**17)
    if lo:
        while s*s>a: s-=eps
    else:
        while s*s<a: s+=eps
    return s
SQPI_LO=sqrt_enc(PI_LO,True); SQPI_HI=sqrt_enc(PI_HI,False)
SQ2_LO=sqrt_enc(F(2),True); SQ2_HI=sqrt_enc(F(2),False)
def erf_series(y):  # y>=0 rational, returns [lo,hi] of sum_{n} (-1)^n y^{2n+1}/(n!(2n+1)) (without 2/sqrt(pi))
    S=F(0); term=y; n=0
    while True:
        t=term/(2*n+1)
        if n>y*y+2 and t<F(1,10**30):
            # alternating with decreasing terms beyond here: remainder bounded by next term
            lo,hi=(S-t,S) if n%2==1 else (S,S+t)
            return (min(S,S+(-1)**n*t),max(S,S+(-1)**n*t))
        S+=(-1)**n*t; n+=1; term=term*y*y/n
@lru_cache(None)
def Phi_enc(l):  # l Fraction; Phi(l)=1/2(1+erf(l/sqrt2))
    a=abs(l)
    ylo=a/SQ2_HI; yhi=a/SQ2_LO
    slo,_=erf_series(ylo); _,shi=erf_series(yhi)   # erf increasing
    elo=2*slo/SQPI_HI; ehi=2*shi/SQPI_LO
    if l>=0: lo,hi=(1+elo)/2,(1+ehi)/2
    else: lo,hi=(1-ehi)/2,(1-elo)/2
    # convert to floats outward
    flo=float(lo); fhi=float(hi)
    flo=np.nextafter(flo,-1); fhi=np.nextafter(fhi,2)
    return flo,fhi
X=[(1,1),(1,-1),(-1,1),(-1,-1)]; POS=[0,3]; NEG=[1,2]
def logit_range(box):  # box: list of 3 (lo,hi) Fractions for w1,w2,beta
    out=[]
    for (x1,x2) in X:
        lo=hi=F(0)
        for c,(a,b) in zip((x1,x2,1),box):
            if c>0: lo+=a;hi+=b
            else: lo-=b;hi-=a
        out.append((lo,hi))
    return out
VERT=np.array(list(itertools.product([0,1],repeat=4)))  # 16x4 choose lo/hi
def pvert(box):
    pr=[ (Phi_enc(lo)[0],Phi_enc(hi)[1]) for lo,hi in logit_range(box)]
    P=np.array(pr) # 4x2
    return P[np.arange(4)[None,:],VERT]  # 16x4
def gmin(V1,V2):
    # V1,V2: (16,4) p(h=+|x). return min over 256 combos of Bayes error
    q1=np.stack([V1,1-V1],-1)  # 16,4,2
    q2=np.stack([V2,1-V2],-1)
    # A[a,b,s1,s2] = sum_{x in POS} q1[a,x,s1]q2[b,x,s2]
    A=np.einsum('axs,bxt->abst',q1[:,POS],q2[:,POS])
    B=np.einsum('axs,bxt->abst',q1[:,NEG],q2[:,NEG])
    g=np.minimum(A,B).sum(axis=(2,3))/4
    return g.min()
MARGIN=1e-12  # float evaluation error of <=64-term nonneg sums, bounded by 64*2^-52*4 < 1e-12
def run(target,N0):
    edges=[F(-1)+F(2*i,N0) for i in range(N0+1)]
    boxes=[]
    for i,j,k in itertools.product(range(N0),repeat=3):
        if edges[k]>=0:   # beta>=0 by sign-flip symmetry (w,b)->(-w,-b) relabels h
            boxes.append(((edges[i],edges[i+1]),(edges[j],edges[j+1]),(edges[k],edges[k+1])))
    allb=[]
    for i,j,k in itertools.product(range(N0),repeat=3):
        allb.append(((edges[i],edges[i+1]),(edges[j],edges[j+1]),(edges[k],edges[k+1])))
    # neuron1: beta>=0 ; neuron2: all  (neuron 2 sign flip also symmetric -> beta2>=0 too)
    stack=[(b1,b2) for b1 in boxes for b2 in boxes]
    cache={}
    def pv(b):
        if b not in cache: cache[b]=pvert(b)
        return cache[b]
    done=0; worst=1; maxdepth=0; nsplit=0
    while stack:
        b1,b2=stack.pop()
        lb=gmin(pv(b1),pv(b2))-MARGIN
        if lb>=target: done+=1; worst=min(worst,lb); continue
        w1=max(b-a for a,b in b1); w2=max(b-a for a,b in b2)
        if max(w1,w2)<F(1,2**12): print('FAIL at',b1,b2,lb); return False
        nsplit+=1
        if w1>=w2: bb,other,first=b1,b2,True
        else: bb,other,first=b2,b1,False
        d=max(range(3),key=lambda i:bb[i][1]-bb[i][0]); a,b=bb[d]; m=(a+b)/2
        for half in ((a,m),(m,b)):
            nb=list(bb); nb[d]=half; nb=tuple(nb)
            stack.append((nb,other) if first else (other,nb))
    print('target',target,'certified; leaf pairs',done,'splits',nsplit,'min leaf bound',worst)
    return True
if __name__=='__main__':
    run(float(sys.argv[1]),int(sys.argv[2]))
