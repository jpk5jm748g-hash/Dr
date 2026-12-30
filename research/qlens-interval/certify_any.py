"""Interval evaluation of Theorem 104.7 (30-GHz cell in arbitrary surroundings)."""
import sys,os,json,time; os.environ.setdefault('NG','22'); os.environ.setdefault('PIECE','4.1'); from certify import *
import re
src=open('anyring.py').read(); src=src[:src.index('kw=json.loads(sys.argv[1])')].replace('    # outside r=79','    return dict(c=c,y=y,loc=loc,mx=mx)\n    # outside r=79')
MODE=sys.argv[1]; kw=json.loads(sys.argv[2]); t0=time.time(); kk={q:v for q,v in kw.items() if q not in ('hm','h','lev')}
if MODE=='solve':
    ns={}; exec(src,ns); ns['c_h']=(kw.get('hm',2.6),kw.get('h',5.),kw.get('lev',2)); ns['quick']=0; d=ns['main'](dict(kk)); c=d['c']; I=np.array([d['loc'][i,j] for i in range(c.nr) for j in range(c.nz)]); save(c,sys.argv[3],y=d['y'],loc=I); sys.exit()
c,d=load(sys.argv[3],dict(kk,metal=False)); loc={(i,j):d['loc'][i*c.nz+j] for i in range(c.nr) for j in range(c.nz)}; e=Eval(c)
if MODE=='eval': o,_=e.run((d['y'],loc)); print('PART',json.dumps(o),flush=True); json.dump(o,open(sys.argv[4],'w')); sys.exit()
# outside r = R2: eta = 1-(1-ramp(z/r)) chi(r)
n=18; import certify; x,w=gauss(n); R2=c.R2; z0,z1=c.Z1/R2,c.Z2/R2; ed=R2*np.arange(1,4.01,.125); sp_=[z0*t/4 for t in range(5)]+[(z0+z1)/2,z1]; tot=0.; rm=0.; wo=[]; k,ik=e.k,e.ik
for a,b in zip(ed[:-1],ed[1:]):
    far=a>=2*R2-1e-9; r=(inp((b-a)/2)*(x+1)+a)*inp(K0); ch=(2-r/(inp(2*R2)*K0)) if far else B(np.ones(n)); dc=(-1/(inp(2*R2)*inp(K0))) if far else 0.
    n0,n1=int(math.ceil(b*z0/12)),int(math.ceil(b*(z1-z0)/12)); sp_=[z0*t/n0 for t in range(n0)]+[z0+(z1-z0)*t/n1 for t in range(n1)]+[z1]
    for u,v in zip(sp_[:-1],sp_[1:]):
        rise=u>=z0-1e-12
        if not far and not rise: continue
        s_=inp((v-u)/2)*(x+1)+inp(u); ram=((s_-inp(z0))/inp(z1-z0)) if rise else B(np.zeros(n)); dr=(1/inp(z1-z0)) if rise else B(np.array(0.))
        r1=B(np.repeat(r.m,n),np.repeat(r.r,n)); s1=B(np.tile(s_.m,n),np.tile(s_.r,n)); X=B(np.repeat(ch.m,n),np.repeat(ch.r,n)); Rm=B(np.tile(ram.m,n),np.tile(ram.r,n)); z=s1*r1; er=-(s1/r1*dr*X)-(1-Rm)*dc; ez=dr/r1*X
        W=B(np.repeat(w.m,n),np.repeat(w.r,n))*B(np.tile(w.m,n),np.tile(w.r,n))*(inp((b-a)/2)*K0*inp((v-u)/2)*inp(math.pi))*r1*r1
        # beam at pairs: one row of r at a time
        for sg in (1,-1):
            F=e.rg.at(r1,sg*z); bm=[[],[]]
            P=[[] for _ in range(6)]
            for i in range(n):
                q=e.beam(r[i:i+1],(sg*z)[i*n:(i+1)*n]); [P[t].append(q[t]) for t in range(6)]
            F=[F[t]+B(np.concatenate([p.m[0] for p in P[t]]),np.concatenate([p.r[0] for p in P[t]])) for t in range(6)]; sz=sg*ez; cr=lambda D:[-(sz*D[1]),sz*D[0]-er*D[2],er*D[1]]
            tot+=usum(4*W.up()*upsq([p/ik for p in cr(F[:3])+cr(F[3:])]))
        best=[1e300,1e300]
        for ax in (0,1):
            for rho in RHO:
                E=(rho+1/rho)/2; one=np.ones(len(AM)); hr_=(b-a)/2*K0; hs=(v-u)/2; rc=(a+b)/2*K0; sc=(u+v)/2
                if ax==0: A=ellipse(rc,hr_,rho); x0,x1=A[0],A[1]; zz=(u*A[0],v*A[1]); Y=A[2]*(1+v); yb=(hr_*(rho-1/rho)/2,v*hr_*(rho-1/rho)/2); rx=rc+hr_*E; rn=rc-hr_*E; sx=v
                else: A=ellipse(sc,hs,rho); x0,x1=a*K0*one,b*K0*one; zz=(np.minimum(A[0]*a,A[0]*b)*K0,A[1]*b*K0); Y=A[2]*b*K0; yb=(0.,b*K0*hs*(rho-1/rho)/2); rx=b*K0; rn=a*K0; sx=sc+hs*E
                f=max(e.rg.sup(x0,x1,zz[0],zz[1],Y),e.rg.sup(x0,x1,-zz[1],-zz[0],Y))+e.beam_sup(*yb); D=1/(z1-z0); chm=1+hr_*2*E/(2*R2*K0); rmp=1+2*hs*E*D; g=(sx/rn*D*chm+(1+rmp)/(2*R2*K0)+D/rn*chm) if rise else (sx*0+2/(2*R2*K0))
                M=2*math.pi*hr_*hs*rx*rx*4*2*6*(2*g*f)**2; best[ax]=min(best[ax],2*rem(M,rho,n))
        rm+=sum(best); wo.append((sum(best),float(a),float(u),best))
wo.sort(key=lambda t:-t[0]); print('WORST',wo[:4]); print('INTERVAL OUTER',json.dumps(kw),'2*base*(sum) with base = |k|^2/(s w):',2*abs(c.k)**2/(c.s*(130.69896))*(tot+rm),tot,'remainder',rm,'%.0fs'%(time.time()-t0),flush=True)
