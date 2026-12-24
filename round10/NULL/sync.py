"""Independent re-synchronisation of the four official MMS FGM L2 burst CDFs
(rules of the manuscript, p. 9231) and unconstrained affine tetrahedron fits.
Writes sync.npz with the keys read by margins.py.
Usage: python3 sync.py data out.npz   |  python3 sync.py --from-npz arrays.npz out.npz (local test of the fit stage)"""
import sys, time, numpy as np
from scipy.interpolate import CubicSpline
T0=time.time(); DEADLINE=900
def load_cdf(d):
    import cdflib
    raw=[]
    for i in range(1,5):
        c=cdflib.CDF(f'{d}/mms{i}_fgm_brst_l2_20150919074024_v4.18.0.cdf'); sc=f'mms{i}'
        t=np.asarray(c.varget('Epoch'),np.int64); s=np.asarray(c.varget('Epoch_state'),np.int64)
        fl=np.asarray(c.varget(sc+'_fgm_flag_brst_l2')).reshape(-1)
        b={q:np.asarray(c.varget(f'{sc}_fgm_b_{q}_brst_l2'),np.float64)[:,:3] for q in ('gse','gsm')}
        p={q:np.asarray(c.varget(f'{sc}_fgm_r_{q}_brst_l2'),np.float64)[:,:3] for q in ('gse','gsm')}
        good=(fl==0)
        for v in b.values(): good&=np.all(np.isfinite(v)&(np.abs(v)<=20000),axis=1)
        raw.append(dict(t=t,s=s,b=b,p=p,good=good))
    t=raw[0]['t']; ok=raw[0]['good'].copy(); br=[None]
    for i,a in enumerate(raw):
        if i:
            j=np.searchsorted(a['t'],t,side='right'); lo=np.clip(j-1,0,len(a['t'])-1); hi=np.clip(j,0,len(a['t'])-1); gap=a['t'][hi]-a['t'][lo]
            ok&=(j>0)&(j<len(a['t']))&(gap>0)&(gap<=20_000_000)&a['good'][lo]&a['good'][hi]
            br.append((lo,hi,np.divide(t-a['t'][lo],gap,out=np.zeros(len(t)),where=gap>0)))
        j=np.searchsorted(a['s'],t,side='right'); lo=np.clip(j-1,0,len(a['s'])-1); hi=np.clip(j,0,len(a['s'])-1); gap=a['s'][hi]-a['s'][lo]
        ok&=(j>0)&(j<len(a['s']))&(gap>0)&(gap<=60_000_000_000)
    tt=t[ok]; base=int(tt[0]); tx=(tt-base)*1e-9; out={'epoch_tt2000_ns':tt}
    for q in ('gse','gsm'):
        bs=[];pl=[];pc=[]
        for i,a in enumerate(raw):
            if i==0: bs.append(a['b'][q][ok])
            else:
                lo,hi,u=br[i]; u=u[ok]; bs.append((1-u[:,None])*a['b'][q][lo[ok]]+u[:,None]*a['b'][q][hi[ok]])
            sx=(a['s']-base)*1e-9; pl.append(np.stack([np.interp(tx,sx,a['p'][q][:,k]) for k in range(3)],1)); pc.append(CubicSpline(sx,a['p'][q],axis=0,extrapolate=False)(tx))
        out[f'{q}_B_nT']=np.stack(bs,1); out[f'{q}_position_linear_km']=np.stack(pl,1); out[f'{q}_position_cubic_km']=np.stack(pc,1)
    return out
def fits(out):
    for q in ('gse','gsm'):
        for m in ('linear','cubic'):
            b=out[f'{q}_B_nT']; p=out[f'{q}_position_{m}_km']
            Q=p[:,1:]-p[:,:1]; Y=b[:,1:]-b[:,:1]; sg=np.linalg.svd(Q,compute_uv=False); idx=np.flatnonzero(sg[:,2]>1e-10*sg[:,0])
            JT=np.linalg.solve(Q[idx],Y[idx]); J=JT.transpose(0,2,1)
            xs=p[idx,0]-np.linalg.solve(J,b[idx,0][:,:,None])[:,:,0]
            wv=np.linalg.solve(Q[idx].transpose(0,2,1),(xs-p[idx,0])[:,:,None])[:,:,0]
            w=np.column_stack((1-wv.sum(1),wv)); ins=w.min(1)>=0
            out[f'{q}_{m}_affine_indices']=idx; out[f'{q}_{m}_affine_inside']=ins
            print(q,m,'epochs',len(b),'usable',len(idx),'inside',int(ins.sum()),flush=True)
    return out
if __name__=='__main__':
    if sys.argv[1]=='--from-npz':
        z=np.load(sys.argv[2],allow_pickle=False); out={k:z[k] for k in z.files if k.endswith(('_B_nT','_km')) or k=='epoch_tt2000_ns'}; dst=sys.argv[3]
    else: out=load_cdf(sys.argv[1]); dst=sys.argv[2]
    out=fits(out); np.savez_compressed(dst,**out); print('elapsed',time.time()-T0)
