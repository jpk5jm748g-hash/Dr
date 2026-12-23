"""Paper 179: exact Rouche/homotopy tolerance (Lemma C-179) on the archived R10 rational polygon.
Replays the acceptance recursion of verify_polygon_r10.py (same float inverse proposals, exact acceptance),
and for every accepted subsegment computes exactly
    tol = (1-e)(1-r)/||Y||,  e=||I-YA||, r = ||Y(B-A)||/(1-e)    (norm: max row sum of |Re|+|Im|)
Under ||M(s)-P(s)|| < tol on that subsegment, P+tau(M-P) is invertible for all tau, so wind det M = wind det P = 2.
Usage: python3 -I tol179.py <a179 dir>   (writes ./tol179.json, or $TOL179_OUT)
"""
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction as F
from pathlib import Path
A179=Path(sys.argv[1]); D=10**12; DINV=10**13
def quant(a,scale):return np.rint(a*scale).astype(np.int64).astype(object)
def norm(r,i):return max(sum(abs(x)+abs(y) for x,y in zip(a,b)) for a,b in zip(r,i))
def mm(ar,ai,br,bi):return ar@br-ai@bi,ar@bi+ai@br
vz=np.load(A179/'polygon_vertices_r10.npz'); VR=vz['real'].astype(object); VI=vz['imag'].astype(object)
samp=np.load(A179/'contour_samples_r10.npz')
assert (np.rint(samp['pencil'].real*D).astype(np.int64)==vz['real']).all()
out={}
for n in (2,4,6,8):
    rr=VR[:,:n,:n]; ii=VI[:,:n,:n]; recs=[]
    def segment(ar,ai,br,bi,scale,j,t0,t1,depth=0):
        Af=np.asarray(ar,float)/scale+1j*np.asarray(ai,float)/scale
        Y=np.linalg.inv(Af);yr=quant(Y.real,DINV);yi=quant(Y.imag,DINV)
        u,v=mm(yr,yi,ar,ai);den=DINV*scale
        e=F(int(norm(np.eye(n,dtype=object)*den-u,-v)),den)
        x,y=mm(yr,yi,br-ar,bi-ai);p=F(int(norm(x,y)),den)
        if e<1 and p/(1-e)<F(1,2*n):
            r=p/(1-e); ny=F(int(norm(yr,yi)),DINV)
            recs.append((j,t0,t1,(1-e)*(1-r)/ny)); return
        mr,mi=ar+br,ai+bi; tm=(t0+t1)/2
        segment(2*ar,2*ai,mr,mi,2*scale,j,t0,tm,depth+1); segment(mr,mi,2*br,2*bi,2*scale,j,tm,t1,depth+1)
    for j in range(len(rr)):
        segment(rr[j],ii[j],rr[(j+1)%len(rr)],ii[(j+1)%len(rr)],D,j,F(0),F(1))
    tmin=min(r[3] for r in recs)
    perbase=[min(r[3] for r in recs if r[0]==j) for j in range(len(rr))]
    out[n]=dict(subsegments=len(recs),min_tol_exact=str(tmin),min_tol=float(tmin),
                per_base_segment_min_tol=[float(x) for x in perbase],
                per_base_segment_min_tol_lower_rational=[str(F(int(x*10**15),10**15)) for x in perbase],
                per_base_segment_min_tol_exact=[str(x) for x in perbase])
    print(n,len(recs),float(tmin),flush=True)
Path(os.environ.get('TOL179_OUT','tol179.json')).write_text(json.dumps(out,indent=1))
