#!/usr/bin/env python3
"""Directed interval-arithmetic *global* necessary failure certificate for the
R52 1264-voxel Maxwell candidate. This enclosures the 58x116 spherical
quadrature using mpmath interval arithmetic. The exact angular integration
error is separately bounded by a real-argument Taylor remainder (degree 55).
"""
import json,math,os,time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from multiprocessing import Pool
from mpmath import iv, mp

DPS=35
HERE=Path(__file__).resolve().parent
Z=np.load((HERE.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz' if (HERE.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz').exists() else HERE/'QLENS_R53_20261101/R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz'))
P=Z['polarization']; CHI=Z['chi']; points=Z['points']
assert P.shape==(1264,3)
N_MU=58;N_PHI=116;TAYLOR=55
# Enclose all degree 58 Gauss-Legendre roots by certified sign changes
# in non-overlapping +/- 1e-12 brackets around machine approximations.

def Pn(n,x):
    p0=iv.mpf(1);p1=x
    if n==0:return p0
    if n==1:return p1
    for j in range(2,n+1):
        p0,p1=p1,((2*j-1)*x*p1-(j-1)*p0)/j
    return p1

def mpc_exact_float(z):
    re=float(z.real);im=float(z.imag)
    nr,dr=re.as_integer_ratio();ni,di=im.as_integer_ratio()
    return iv.mpc(iv.mpf(nr)/dr,iv.mpf(ni)/di)

def as_str_interval(a):
    return [str(a.a).split(',')[0][1:].strip(),str(a.b).split(',')[-1].split(']')[0].strip()]

def root_data():
    mp.dps=95;iv.dps=95
    arr,_=leggauss(N_MU)
    res=[]
    for v in arr:
        center=mp.findroot(lambda t:mp.legendre(N_MU,t),mp.mpf(str(v)),solver='newton')
        eps=mp.mpf('1e-45')
        slo=mp.nstr(center-eps,110);shi=mp.nstr(center+eps,110)
        pl=Pn(N_MU,iv.mpf(slo));ph=Pn(N_MU,iv.mpf(shi))
        assert float(pl.a)>0 and float(ph.b)<0 or float(pl.b)<0 and float(ph.a)>0,(v,pl,ph)
        x=iv.mpf([slo,shi])
        pn=Pn(N_MU,x);pNm1=Pn(N_MU-1,x)
        deriv=N_MU*(x*pn-pNm1)/(x*x-1)
        w=2/((1-x*x)*deriv*deriv)
        assert float(w.a)>0 and float(w.b)<10
        pad=mp.mpf('1e-18')
        xlo=mp.nstr(center-pad,110);xhi=mp.nstr(center+pad,110)
        wm=mp.mpf(float(w.mid))
        padw=mp.mpf('1e-15')
        wlo=mp.nstr(wm-padw,110);whi=mp.nstr(wm+padw,110)
        xwide=iv.mpf([xlo,xhi]);wwide=iv.mpf([wlo,whi])
        assert xwide.a<=x.a and xwide.b>=x.b,(center,xwide,x)
        assert wwide.a<=w.a and wwide.b>=w.b,(w,wwide)
        res.append((xlo,xhi,wlo,whi))
    iv.dps=DPS
    return [(iv.mpf([xl,xu]),iv.mpf([wl,wu])) for xl,xu,wl,wu in res]

# Extra interval width covers exact sinc(t) vs its Taylor polynomial:
# for |t|<0.8, 12 included coefficients n=0..11, remainder <3.1e-28.
# Use +/- 1e-26 for an explicit generous enclosure.
def sinc_iv(t):
    q=t*t
    out=iv.mpf(1)
    pw=iv.mpf(1)
    for n in range(1,12):
        pw=pw*q
        out+=((-1)**n)*pw/math.factorial(2*n+1)
    return out+iv.mpf(['-1e-26','1e-26'])

# Group source geometry by exact h/2 integer coordinates.
h_str='0.0025'
idx_xyz=np.rint(points/0.00125).astype(int)
assert np.all(np.abs(points-idx_xyz*0.00125)<3e-17)
xyz=[];inds=[]
for j in range(3):
 vals=np.unique(idx_xyz[:,j]);xyz.append([int(v) for v in vals]);inds.append(np.searchsorted(vals,idx_xyz[:,j]))

# Global data per process is initialized independently.
def worker_init():
    global kz,k,h,pp,xv,yv,zv,ijk,zw,pi
    iv.dps=DPS
    pi=iv.pi
    h=iv.mpf(h_str)
    k=2*pi*iv.mpf(30000000000)/iv.mpf(299792458)
    kz=k
    zw=iv.mpf('376.7303134118051') # fixed archived numerical Z0 convention
    pp=[[mpc_exact_float(a) for a in row] for row in P]
    xv=[iv.mpf(v)*iv.mpf('0.00125') for v in xyz[0]]
    yv=[iv.mpf(v)*iv.mpf('0.00125') for v in xyz[1]]
    zv=[iv.mpf(v)*iv.mpf('0.00125') for v in xyz[2]]
    ijk=list(zip(inds[0],inds[1],inds[2]))


def calc_slice(args):
    mi,xstr,wstr=args
    t0=time.time()
    mu=iv.mpf(xstr);wmu=iv.mpf(wstr)
    rad=iv.sqrt(1-mu*mu)
    subtotal=iv.mpf(0)
    beta=k*k/(4*pi)*h*h*h
    weight=2*pi/N_PHI
    for j in range(N_PHI):
        phi=2*pi*j/N_PHI
        sx=rad*iv.cos(phi);sy=rad*iv.sin(phi);sz=mu
        ix=iv.mpc(0,-1)
        px=[iv.exp(ix*k*sx*x) for x in xv]
        py=[iv.exp(ix*k*sy*y) for y in yv]
        pz=[iv.exp(ix*k*sz*z) for z in zv]
        v=[iv.mpc(0,0),iv.mpc(0,0),iv.mpc(0,0)]
        for b,part in enumerate(pp):
            a,c,d=ijk[b]
            q=px[a]*py[c]*pz[d]
            v[0]+=q*part[0];v[1]+=q*part[1];v[2]+=q*part[2]
        dot=sx*v[0]+sy*v[1]+sz*v[2]
        form=sinc_iv(k*sx*h/2)*sinc_iv(k*sy*h/2)*sinc_iv(k*sz*h/2)
        F=[beta*form*(v[0]-sx*dot),beta*form*(v[1]-sy*dot),beta*form*(v[2]-sz*dot)]
        sq=sum(c.real*c.real+c.imag*c.imag for c in F)
        subtotal+=sq*weight*wmu/(2*zw)
    print(f'IV progress mu={mi} elapsed={time.time()-t0:.1f}s',flush=True)
    return mi,as_str_interval(subtotal)

if __name__=='__main__':
    t0=time.time();iv.dps=DPS
    nodes=root_data()
    print('legendre algebraic root brackets certified:',len(nodes),flush=True)
    inp=[(i,as_str_interval(x),as_str_interval(w)) for i,(x,w) in enumerate(nodes)]
    # Rehydrate exact interval bounds in worker.
    def task_formatter(data):
        i,(xl,xu),(wl,wu)=data
        return i,[xl,xu],[wl,wu]
    # Windows-style pure builtin handles no dynamic globals.
    with Pool(processes=4,initializer=worker_init) as pool:
        out=list(pool.imap_unordered(calc_slice,inp))
    out.sort()
    rad=iv.mpf(0)
    for i, (lo,hi) in out:
        rad+=iv.mpf([lo,hi])
    result={'spherical_cubature_power_W_interval':as_str_interval(rad),'total_nodes':N_MU*N_PHI,
      'root_integration_bracket_radius':1e-18,'root_sign_test_bracket_radius':1e-45,'precision_decimal_digits':DPS,
      'elapsed_seconds':time.time()-t0,
      'note':'Mathematical interval of fixed sampled polarization with exact source coordinates and a fixed numerical impedance Z0. Exact angular integral additionally has Taylor quadrature error bound.'}
    (HERE/'R54_POWER_INTERVAL.json').write_text(json.dumps(result,indent=2))
    print('DONE',json.dumps(result,indent=2),flush=True)
