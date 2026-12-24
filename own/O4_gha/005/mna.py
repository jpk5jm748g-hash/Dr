"""Independent sparse nodal (MNA) AC solution of the R25 2692-node network at 100 kHz.
Reads r25_private_results/r25_full.cir written by rebuild.py and solves it directly."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys, re, json
w=2*np.pi*1e5
lines=open('r25_private_results/r25_full.cir').read().split('\n')
names={};rows=[]
def nid(s):
    if s=='0':return -1
    if s not in names:names[s]=len(names)
    return names[s]
el=[]
for L in lines:
    t=L.split()
    if not t or t[0].startswith('.') or t[0] in('set','ac','wrdata','quit') or L.startswith('Private'):continue
    k=t[0][0];a,b=nid(t[1]),nid(t[2])
    if k=='V':el.append(('V',a,b,1.0));continue
    v=float(t[3]);y={'R':1/v,'C':1j*w*v,'L':1/(1j*w*v)}[k];el.append(('Y',a,b,y))
n=len(names);I=[];J=[];D=[];src=[e for e in el if e[0]=='V'][0]
for e in el:
    if e[0]!='Y':continue
    _,a,b,y=e
    for (p,q,s) in((a,a,1),(b,b,1),(a,b,-1),(b,a,-1)):
        if p>=0 and q>=0:I.append(p);J.append(q);D.append(s*y)
# voltage source row/col
m=n;I+= [src[1],m];J+=[m,src[1]];D+=[1,1]
A=sp.csc_matrix((D,(I,J)),shape=(n+1,n+1),dtype=complex)
rhs=np.zeros(n+1,complex);rhs[m]=1.0
x=sl.spsolve(A,rhs);res=np.linalg.norm(A@x-rhs)/np.linalg.norm(rhs)
out={p:x[names[p]] for p in('n2689','n2690','n2691','n2692')}
print('relative residual',res)
for p,v in out.items():print(p,v.real,v.imag)
json.dump({p:[v.real,v.imag] for p,v in out.items()}|{'residual':res},open('mna_ports.json','w'),indent=1)
