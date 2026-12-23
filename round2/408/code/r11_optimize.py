"""Finite-menu continuous return-temperature optimum for fixed discrete primary flows.
Exact breakpoint argument in real arithmetic; computed in binary64, not interval-certified.
Heat cap is enforced via the feasible continuous return interval (no clipping history).
"""
import numpy as np,json,time
import r10_plant as p
D=p.DATA;F=p.FIG

def lower_hull(lines):
    # lower envelope for x increasing: descending slopes, smallest intercept at ties.
    lines=sorted(lines,key=lambda z:(-z[0],z[1]));h=[];starts=[]
    for a,b in lines:
        if h and a==h[-1][0]:continue
        while h:
            x=(b-h[-1][1])/(h[-1][0]-a)
            if x>starts[-1]:break
            h.pop();starts.pop()
        if not h:x=-np.inf
        h.append((a,b));starts.append(x)
    return h,starts

def affine(p0,p1):return np.stack([p1-p0,p0],axis=-1)

def model(g,m,ax=16):
    steps=len(g)-1;c=m*p.CP;rock=348.15;vr=10;ret0=328.15;ret1=329.15
    dn0=p.vertical(ret0,m,vr,.03,True);dn1=p.vertical(ret1,m,vr,.03,True);r,dp,pw,*_=p.hydraulic(m,3.);dg=np.diff(g,axis=0);dz=p.L/ax;b=dz/(c/p.N);ra=b/-np.expm1(-b/r)
    mat=np.kron(np.eye(ax),np.eye(p.N)*ra+dg[0])+np.kron(np.tril(np.ones((ax,ax)),-1),b*np.eye(p.N));inv=np.linalg.inv(mat);q=np.zeros((steps,ax,p.N));one=np.ones(ax*p.N)
    for i in range(steps):
        hist=np.einsum('ijk,ilk->lj',dg[1:i+1][::-1],q[:i]) if i else np.zeros((ax,p.N));q[i]=(inv@(one-hist.ravel())).reshape(ax,p.N)
    assert q.min()>0
    def vals(dn,ret):
        heat=q.sum((1,2))*dz*(rock-dn);hot=p.vertical(dn+heat/c,m,vr,.03,False);return c*(hot-ret),hot
    h0,t0=vals(dn0,ret0);h1,t1=vals(dn1,ret1);H=affine(h0,h1);T=affine(t0,t1);assert (H[:,0]<0).all();l=max(0.,float(np.max((550000-H[:,1])/H[:,0])));u=4.;return H,T,pw,l,u

def candidates(H,T,m,l,u,cc):
    c=m*p.CP;xx=[l,u];alllines=[]
    for t in range(len(H)):
        row=[]
        for a in cc:
            slopes=(c*T[t,0]/a['denom']);inter=c*(T[t,1]-5-a['bt'])/a['denom'];lim=min(p.B['ORC_mass_target_kg_s'],p.B['gross_generator_target_kW']*1000/(.96*a['wt']),p.B['heater_area_target_m2']*p.B['heater_U_assumed_W_m2K']*5/a['qin'],p.B['condenser_area_target_m2']*p.B['condenser_U_assumed_W_m2K']*7/a['qout']);lines=[tuple(H[t]/a['qin']),(0.,lim),*zip(slopes,inter)];h,st=lower_hull(lines)
            for v in st[1:]:
                if l<v<u:xx.append(v)
            for j,(a0,b0) in enumerate(h):
                if a0!=0:
                    v=-b0/a0
                    if max(l,st[j])<v<min(u,st[j+1] if j+1<len(st) else np.inf):xx.append(v)
            gain=.96*a['wt']-a['wp']/.94+p.FAN*(a['qin']-a['qout']);assert gain>0
            row.append((np.array(h),gain))
        alllines.append(row)
    return np.unique(xx),alllines

def evaluate(H,T,pw,m,xx,lines):
    val=np.zeros(len(xx));heat=np.zeros(len(xx));
    for t,row in enumerate(lines):
        ht=H[t,0]*xx+H[t,1];best=np.zeros(len(xx))
        for hs,ga in row:
            z=np.maximum(0,np.min(hs[:,0,None]*xx[None,:]+hs[:,1,None],axis=0));best=np.maximum(best,ga*z)
        val+=best-p.FAN*ht-pw-p.FIX;heat+=ht
    return val/len(H),heat/len(H)

def main():
    cc=p.cycles(30);cases=[];records=[]
    for name in ['wall_64_240','wall_48_240_layered']:
      g=np.load(D/(name+'.npz'))['G']
      for m in [10.,12.,14.,16.,18.]:
        H,T,pw,l,u=model(g,m);assert l<=u
        xx,lines=candidates(H,T,m,l,u,cc);val,heat=evaluate(H,T,pw,m,xx,lines);j=int(np.argmax(val));best=float(xx[j]);
        dense=np.linspace(l,u,1001);dv,_=evaluate(H,T,pw,m,dense,lines);assert val[j]>=dv.max()-1e-7
        row=dict(model=name,m_kg_s=m,return_min_C=55+l,return_max_C=59.,breakpoints=len(xx),best_return_C=55+best,best_net_W=float(val[j]),heat_W=float(heat[j]),dense_max_W=float(dv.max()),max_surface_heat_W=float(np.max(H[:,0]*best+H[:,1])));cases.append(row)
        records.extend(dict(model=name,m_kg_s=m,return_C=55+x,net_W=v) for x,v in zip(xx,val));print(row,flush=True)
    p.writecsv('r11_optima.csv',cases);p.writecsv('r11_breakpoints.csv',records)
    # Verify direct R10 time evolution at each optimum (same kernel and no cap clipping)
    old=p.unbounded;out=[]
    for row in cases:
        g=np.load(D/(row['model']+'.npz'))['G'];p.unbounded=lambda st,k,cv:(g,0.)
        a,h=p.run('verify',steps=240,ax=16,m=row['m_kg_s'],ret=row['best_return_C']+273.15,cap_W=None);err=abs(a['net_kW']*1000-row['best_net_W']);assert err<1e-5,(row,err);out.append(dict(model=row['model'],flow=row['m_kg_s'],error_W=err))
    p.unbounded=old;(D/'r11_opt_audit.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
