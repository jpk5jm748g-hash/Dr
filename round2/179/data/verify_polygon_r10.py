#!/usr/bin/env python3
"""Exact certificate for rounded finite matrix polygon only, NOT for the analytic Maxwell pencil.
Sample input: contour_samples_r10.npz. NumPy proposes inverse; all acceptance and winding exact integers/Fractions.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from fractions import Fraction as F
from pathlib import Path
import json,platform
D=10**12
DINV=10**13
# Gaussian integer arithmetic for Bareiss determinant.
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    den=b[0]*b[0]+b[1]*b[1];u=a[0]*b[0]+a[1]*b[1];v=a[1]*b[0]-a[0]*b[1]
    assert den and u%den==v%den==0
    return (u//den,v//den)
def det(ar,ai):
    n=len(ar);a=[[(int(ar[i,j]),int(ai[i,j])) for j in range(n)] for i in range(n)];d=(1,0);sign=1
    for k in range(n-1):
        if a[k][k]==(0,0):
            p=next((i for i in range(k+1,n) if a[i][k]!=(0,0)),None)
            if p is None:return (0,0)
            a[k],a[p]=a[p],a[k];sign=-sign
        t=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):a[i][j]=div(sub(mul(a[i][j],t),mul(a[i][k],a[k][j])),d)
        for i in range(k+1,n):a[i][k]=(0,0)
        d=t
    return (sign*a[-1][-1][0],sign*a[-1][-1][1])
def quant(a,scale):return np.rint(a*scale).astype(np.int64).astype(object)
def norm(r,i):return max(sum(abs(x)+abs(y) for x,y in zip(a,b)) for a,b in zip(r,i))
def mm(ar,ai,br,bi):return ar@br-ai@bi,ar@bi+ai@br
samples=np.load('contour_samples_r10.npz')['pencil']
np.savez_compressed('polygon_vertices_r10.npz',real=np.rint(samples.real*D).astype(np.int64),imag=np.rint(samples.imag*D).astype(np.int64),denominator=D)
rows=[]
for n in (2,4,6,8):
    a=samples[:,:n,:n]; rr=quant(a.real,D);ii=quant(a.imag,D)
    count=0;num=0;maxr=F(0);maxinvres=F(0);maxdepth=0
    def crossing(a,b):
        x,y=a;u,v=b
        if y<=0<v:return int(x*v-u*y>0)
        if v<=0<y:return -int(u*y-x*v>0)
        return 0
    def segment(ar,ai,br,bi,scale,depth=0):
        nonlocal_dummy=None
        # Inverse proposal at exact rational starting matrix; only verification is exact.
        A=np.asarray(ar,float)/scale+1j*np.asarray(ai,float)/scale
        Y=np.linalg.inv(A);yr=quant(Y.real,DINV);yi=quant(Y.imag,DINV)
        u,v=mm(yr,yi,ar,ai);den=DINV*scale
        e=F(int(norm(np.eye(n,dtype=object)*den-u,-v)),den)
        x,y=mm(yr,yi,br-ar,bi-ai);p=F(int(norm(x,y)),den)
        if e<1 and p/(1-e)<F(1,2*n):
            left,right=det(ar,ai),det(br,bi);assert left!=(0,0) and right!=(0,0) and left[1]!=0 and right[1]!=0
            return crossing(left,right),1,p/(1-e),e,depth
        assert depth<12
        mr,mi=ar+br,ai+bi
        l=segment(2*ar,2*ai,mr,mi,2*scale,depth+1);r=segment(mr,mi,2*br,2*bi,2*scale,depth+1)
        return l[0]+r[0],l[1]+r[1],max(l[2],r[2]),max(l[3],r[3]),max(l[4],r[4])
    for j in range(len(rr)):
        r=segment(rr[j],ii[j],rr[(j+1)%len(rr)],ii[(j+1)%len(rr)],D)
        count+=r[0];num+=r[1];maxr=max(maxr,r[2]);maxinvres=max(maxinvres,r[3]);maxdepth=max(maxdepth,r[4])
    assert count==2
    row=dict(rank=n,base_segments=len(rr),verified_subsegments=num,max_relative_step_exact=str(maxr),max_relative_step=float(maxr),max_inverse_residual=float(maxinvres),max_bisection_depth=maxdepth,winding_exact=count);rows.append(row);print(row,flush=True)
out=dict(scope='Exact winding of rational polygonal matrix path rounded from projected R10 samples only. No Maxwell contour interpolation, discretization, complement or continuum count certified.',denominator=D,inverse_proposal_denominator=DINV,python=platform.python_version(),rows=rows)
Path('polygon_r10_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
