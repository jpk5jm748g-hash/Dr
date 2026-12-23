#!/usr/bin/env python3
"""
Certified lower bound for the Chapter-1 homochirality jump quasipotential W.

Method: maximise a piecewise-linear subsolution U on a graded triangulation,
    max t   s.t.  U >= t on the diagonal and on the far boundary,
                  U <= 0 on the starting cell,
                  sup_{z in T} H(z, grad U|_T) <= 0  for every triangle T.
H(z,p) = sum_nu l_nu(z) (e^{p.nu} - 1) is convex in p, so each constraint is
convex and is handled by cutting planes; the supremum over a triangle is exact
because every rate l_nu is monotone in x and y (max/min at vertices).

Output: U.npy, mesh.npy, and the LP value. tools/qp_verify.py then re-checks the
same certificate in exact rational arithmetic.
"""
import argparse, time, json, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog

j = v = 1/2000.; d = 0.1; u = 551/500.; b = 1.0; c = 9.0; r = 1/1000.
NUx = np.array([1,-1,0,0,1,-1,-1,1], float)
NUy = np.array([0,0,1,-1,1,-1,1,-1], float)

def rates(x, y):
    return np.stack([j+u*x, d*x+b*x*x, j+u*y, d*y+b*y*y,
                     np.full_like(x, v), c*x*y, r*x, r*y], -1)

def mesh(dens, xmax=2.25):
    return np.unique(np.concatenate([
        [0.0],
        np.geomspace(2e-4, 0.12, int(18*dens)),
        np.linspace(0.12, 0.6,  int(14*dens)),
        np.linspace(0.6,  1.05, int(16*dens)),
        np.linspace(1.05, xmax, int(11*dens))]))

def build(XN, YN):
    NX, NY = len(XN), len(YN)
    idx = lambda i, k: i*NY + k
    n0=[];n1=[];n2=[];HX=[];HY=[];VX=[];VY=[];SG=[]
    for i in range(NX-1):
        for k in range(NY-1):
            hx = XN[i+1]-XN[i]; hy = YN[k+1]-YN[k]
            n0 += [idx(i,k), idx(i+1,k+1)]
            n1 += [idx(i+1,k), idx(i,k+1)]
            n2 += [idx(i,k+1), idx(i+1,k)]
            HX += [hx,hx]; HY += [hy,hy]; SG += [1,-1]
            VX += [[XN[i],XN[i+1],XN[i]], [XN[i+1],XN[i],XN[i+1]]]
            VY += [[YN[k],YN[k],YN[k+1]], [YN[k+1],YN[k+1],YN[k]]]
    return (np.array(n0),np.array(n1),np.array(n2),np.array(HX),np.array(HY),
            np.array(VX),np.array(VY),np.array(SG,float), NX*NY, idx)

def worst(VX, VY, P1, P2):
    """exact sup over each triangle of H(.,p) and its p-gradient there"""
    E = np.exp(P1[:,None]*NUx[None,:] + P2[:,None]*NUy[None,:]) - 1.0
    R = np.stack([rates(VX[:,k], VY[:,k]) for k in range(3)], 0)
    L = np.where(E > 0, R.max(0), R.min(0))
    W = L*(E+1)
    return np.sum(L*E,1), (W*NUx[None,:]).sum(1), (W*NUy[None,:]).sum(1)

def solve(dens, hours, out, pmax=10.0, prune_every=12, keep_slack=5e-3, eps=1e-7):
    XN = mesh(dens); YN = XN.copy()
    n0,n1,n2,HX,HY,VX,VY,SG,nn,idx = build(XN,YN)
    T = len(n0); CX = SG/HX; CY = SG/HY
    NX, NY = len(XN), len(YN)
    print('mesh %dx%d  nodes %d  triangles %d' % (NX,NY,nn,T), flush=True)
    rows=[];cols=[];vals=[];rhs=[]
    def add(P1,P2,only_bad=True):
        nonlocal rows,cols,vals,rhs
        nrm=np.hypot(P1,P2); f=np.minimum(1.,12./np.maximum(nrm,1e-12)); P1=P1*f; P2=P2*f
        H,g1,g2 = worst(VX,VY,P1,P2)
        # strictness margin: certify H(z,p) + eps*|p| <= 0, which is still convex in p
        nn_ = np.hypot(P1,P2); H = H + eps*nn_
        g1 = g1 + eps*P1/np.maximum(nn_,1e-300); g2 = g2 + eps*P2/np.maximum(nn_,1e-300)
        ok = np.isfinite(H)&np.isfinite(g1)&np.isfinite(g2)
        sel = ok & ((H > 1e-12) if only_bad else np.ones(T,bool))
        for t in np.nonzero(sel)[0]:
            k = len(rhs)
            rows += [k]*4; cols += [n1[t],n0[t],n2[t],n0[t]]
            vals += [g1[t]*CX[t], -g1[t]*CX[t], g2[t]*CY[t], -g2[t]*CY[t]]
            rhs.append(g1[t]*P1[t] + g2[t]*P2[t] - H[t])
        return int(sel.sum())
    for a1,a2 in ((0,0),(-1,1),(1,-1),(-2,2),(2,-2),(-.5,.5),(.5,-.5),(-3,3),(-4,2),(-6,3)):
        add(np.full(T,float(a1)), np.full(T,float(a2)), only_bad=False)
    # fixed linear constraints: |p| <= pmax and the per-channel necessary caps
    R3 = np.stack([rates(VX[:,k],VY[:,k]) for k in range(3)],0)
    RMIN = R3.min(0); SMAX = R3.max(0).sum(1)
    rr=[];cc=[];vv=[];bb=[]
    for t in range(T):
        for s_ in (1.,-1.):
            k=len(bb); rr+=[k,k]; cc+=[n1[t],n0[t]]; vv+=[s_*CX[t],-s_*CX[t]]; bb.append(pmax)
            k=len(bb); rr+=[k,k]; cc+=[n2[t],n0[t]]; vv+=[s_*CY[t],-s_*CY[t]]; bb.append(pmax)
        for q in range(8):
            lmin = RMIN[t,q]
            if lmin <= 1e-12: continue
            cap = np.log1p(SMAX[t]/lmin)
            if cap >= 2*pmax: continue
            ax,ay = NUx[q],NUy[q]; k=len(bb)
            if ax: rr+=[k,k]; cc+=[n1[t],n0[t]]; vv+=[ax*CX[t],-ax*CX[t]]
            if ay: rr+=[k,k]; cc+=[n2[t],n0[t]]; vv+=[ay*CY[t],-ay*CY[t]]
            bb.append(cap)
    FIX = sp.coo_matrix((vv,(rr,cc)), shape=(len(bb), nn+1)).tocsr(); FIXb = np.array(bb)
    diag = [idx(i,i) for i in range(1, min(NX,NY))]
    far  = [idx(NX-1,k) for k in range(NY)] + [idx(i,NY-1) for i in range(NX)]
    targets = sorted(set(diag) | set(far))
    si = int(np.searchsorted(XN, 0.999749937)) - 1
    start = [idx(si,0), idx(si+1,0), idx(si,1), idx(si+1,1)]
    def lp():
        A = sp.coo_matrix((vals,(rows,cols)), shape=(len(rhs), nn)).tocsr()
        blocks=[sp.hstack([A, sp.csr_matrix((len(rhs),1))]), FIX]; bs=[np.array(rhs), FIXb]
        rr=[];cc=[];vv=[]
        for m,nd in enumerate(targets): rr+=[m,m]; cc+=[nn,nd]; vv+=[1.,-1.]
        blocks.append(sp.coo_matrix((vv,(rr,cc)), shape=(len(targets), nn+1)).tocsr()); bs.append(np.zeros(len(targets)))
        rr=[];cc=[];vv=[]
        for m,nd in enumerate(start): rr.append(m); cc.append(nd); vv.append(1.)
        blocks.append(sp.coo_matrix((vv,(rr,cc)), shape=(len(start), nn+1)).tocsr()); bs.append(np.zeros(len(start)))
        obj = np.zeros(nn+1); obj[-1] = -1.
        return linprog(obj, A_ub=sp.vstack(blocks).tocsc(), b_ub=np.concatenate(bs),
                       bounds=[(-3.,3.)]*nn + [(None,1.2)], method='highs')
    t0 = time.time(); it = 0; U = None; val = None
    while time.time() - t0 < hours*3600:
        res = lp()
        if not res.success:
            print('LP failed:', res.message, flush=True); break
        U = res.x[:nn]; val = res.x[-1]
        P1 = CX*(U[n1]-U[n0]); P2 = CY*(U[n2]-U[n0])
        H,_,_ = worst(VX,VY,P1,P2); mx = float(np.nanmax(H + eps*np.hypot(P1,P2)))
        print('it %4d  t=%.6f  maxH=%.4g  cuts=%d  %.0fs' % (it, val, mx, len(rhs), time.time()-t0), flush=True)
        np.save(out+'_U.npy', U); np.save(out+'_mesh.npy', XN)
        json.dump(dict(iter=it, value=float(val), maxH=mx, nodes=int(nn), tris=int(T),
                       feasible=bool(mx <= 0)), open(out+'_status.json','w'))
        if mx <= 0:
            print('FEASIBLE: certified lower bound (float) W >=', val, flush=True); break
        if add(P1,P2) == 0: break
        it += 1
        if prune_every and it % prune_every == 0 and len(rhs) > 4*T:
            A = sp.coo_matrix((vals,(rows,cols)), shape=(len(rhs), nn)).tocsr()
            slack = np.array(rhs) - A.dot(U)
            keep = np.nonzero(slack < keep_slack)[0]
            kset = set(keep.tolist()); nr=[];nc=[];nv=[];nb=[]; remap={}
            for i2,k in enumerate(keep): remap[int(k)] = i2
            for a,bq,cq in zip(rows,cols,vals):
                if a in kset: nr.append(remap[a]); nc.append(bq); nv.append(cq)
            nb = [rhs[int(k)] for k in keep]
            rows,cols,vals,rhs = nr,nc,nv,nb
            print('   pruned to %d cuts' % len(rhs), flush=True)
    return U, XN, val

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--dens', type=float, default=1.0)
    ap.add_argument('--hours', type=float, default=5.0)
    ap.add_argument('--out', default='qp')
    ap.add_argument('--eps', type=float, default=1e-7)
    a = ap.parse_args()
    solve(a.dens, a.hours, a.out, eps=a.eps)
