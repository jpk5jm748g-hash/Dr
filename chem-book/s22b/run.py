"""A-T Watson-Crick and stacked pairs (S22 geometries): DF-HF + frozen-core DF-MP2 with counterpoise, one fragment per job."""
import sys,json,time
from ase.data.s22 import create_s22_system
from pyscf import gto,scf,mp,lib
from pyscf.mp import dfmp2
cx,frag,basis,mode=sys.argv[1:5];lib.num_threads(4);t0=time.time()
at=create_s22_system({'WC':'Adenine-thymine_Watson-Crick_complex','stack':'Adenine-thymine_complex_stack'}[cx])
import networkx as nx,numpy as np
S=at.get_chemical_symbols();R=at.get_positions();r={'H':.31,'C':.76,'N':.71,'O':.66};G=nx.Graph();G.add_nodes_from(range(len(S)))
for i in range(len(S)):
    for j in range(i):
        if np.linalg.norm(R[i]-R[j])<1.25*(r[S[i]]+r[S[j]]):G.add_edge(i,j)
c=sorted(nx.connected_components(G),key=lambda s:-len(s));assert len(c)==2,[len(x) for x in c]
A=[s for s in c if 'O' not in [S[i] for i in s]][0];B=[s for s in c if s is not A][0];assert len(A)==15 and len(B)==15
use={'AB':(A|B,set()),'A':(A,B),'B':(B,A),'a':(A,set()),'b':(B,set())}[frag]
atoms=[(S[i] if i in use[0] else 'ghost-'+S[i],R[i]) for i in range(len(S)) if i in use[0]|use[1]]
m=gto.M(atom=atoms,basis=basis,verbose=3,max_memory=13000)
mf=scf.RHF(m).density_fit();mf.conv_tol=1e-9;mf.diis_space=10
out=dict(complex=cx,frag=frag,basis=basis,mode=mode,nao=m.nao)
if mode=='gas':
    e=mf.kernel();fc=sum(S[i]!='H' for i in use[0]);print('HF',e,time.time()-t0,flush=True)
    ec=dfmp2.DFMP2(mf,frozen=fc).kernel(with_t2=False)[0];out.update(HF=e,corr=ec,conv=bool(mf.converged),frozen=fc)
else:
    e=mf.kernel();s=mf.PCM();s.with_solvent.method='IEF-PCM';s.with_solvent.eps=78.3553;es=s.kernel();out.update(HF=e,HF_PCM=es,conv=bool(mf.converged and s.converged))
print('RESULT',json.dumps(out),round(time.time()-t0),flush=True)
