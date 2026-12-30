"""What coupler errors do to the 28 x 4 matrix: every coupler has the angle pi/4+delta; phases are re-set element by element (calibration); where a splitting cannot be reached the nearest one is taken."""
import json,math,cmath,numpy as np
FULL=json.load(open('mesh_full.json')); D=np.exp(1j*np.array(FULL['exact_D_phase_values_rad'])); E=[]
for r in reversed(FULL['rotations']): i,j=[q-1 for q in r['modes_1based']]; E.append((i,j,np.array([[complex(*c) for c in row] for row in r['G_left_rows']]).conj().T))
BS=lambda d:np.array([[math.cos(math.pi/4+d),1j*math.sin(math.pi/4+d)],[1j*math.sin(math.pi/4+d),math.cos(math.pi/4+d)]])
def build(del1,del2):
    U=np.eye(28,dtype=complex); d=D.copy()
    order=E
    for n,(i,j,G) in enumerate(order):
        A=G@np.diag([d[i],d[j]]); s=abs(A[0,0])
        Z=lambda t:BS(del2[n])@np.diag([cmath.exp(2j*t),1])@BS(del1[n]); f=lambda t:abs(Z(t)[0,0])
        lo,hi=f(0),f(math.pi/2); s_=min(max(s,min(lo,hi)),max(lo,hi)); a,b=0.,math.pi/2
        for _ in range(60): m=(a+b)/2; a,b=(m,b) if (f(m)<s_)==(lo<hi) else (a,m)
        z=Z(a); ph=lambda c:c/abs(c) if abs(c)>1e-9 else 1.
        # outer phases: match the larger elements
        if abs(A[0,1])>1e-9: x=ph(A[0,1])/ph(z[0,1]); p=ph(A[0,0])/ph(z[0,0])/x if abs(A[0,0])>1e-9 else 1.; y=ph(A[1,0])/ph(z[1,0])/p
        else: x=1.; p=ph(A[0,0])/ph(z[0,0]); y=ph(A[1,1])/ph(z[1,1])
        M=np.diag([x,y])@z@np.diag([p,1]); U[[i,j]]=M@U[[i,j]] if 0 else np.linalg.inv(np.diag([d[i],d[j]])) @ np.zeros((2,2))@U[[i,j]] if 0 else M@U[[i,j]]; d[i]=d[j]=1.
    return U
def ref():
    return build(np.zeros(len(E)),np.zeros(len(E)))
if __name__=='__main__':
    U0=ref(); C0=U0[:,:4]; print('IDEAL isometry',np.linalg.norm(C0.conj().T@C0-np.eye(4)),'weights',np.round(np.sum(abs(C0)**2,1)*7,3)[:8]); rng=np.random.default_rng(1)
    def rows(C): return max(np.linalg.norm(np.outer(a.conj(),a)-np.outer(b.conj(),b)) for a,b in zip(C,C0))
    def smin(C):
        H=lambda c:np.concatenate([abs(c)**2]+[[math.sqrt(2)*(c[a].conj()*c[b]).real,math.sqrt(2)*(c[a].conj()*c[b]).imag] for a in range(4) for b in range(a+1,4)]); return np.linalg.svd(np.array([H(c) for c in C]),compute_uv=False)[-1]
    print('SMIN ideal',smin(C0)); s=np.array([abs(G[0,0]) for i,j,G in E]); print('SPLIT |T00| histogram',np.histogram(s,10,(0,1))[0],'below .1',(s<.1).sum(),'above .995',(s>.995).sum())
    for com in (0,.02,.05,.08,.12,.16):
        for ind in (.01,):
            R=[];S=[]
            for t in range(20):
                a=com+rng.normal(0,ind,len(E)); b=com+rng.normal(0,ind,len(E)); C=build(a,b)[:,:4]; R.append(rows(C)); S.append(smin(C))
            print('COUPLER common %.2f rad, individual %.2f: largest row error %.4f, smallest sigma_min %.4f'%(com,ind,max(R),min(S)),flush=True)
