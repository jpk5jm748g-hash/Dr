import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,A,BETA,DELTA,C
from r67_least_squares_refine import quadrature_samples
import numpy as np, time
from scipy.linalg import lstsq,svdvals
p=Problem(); tic=time.time();r,z,vol=quadrature_samples(p,2);ns=len(r)
B=p.basis(r,z);bs=np.zeros((3*ns,3*p.n),complex)
for k in range(3):bs[k*ns:(k+1)*ns,k*p.n:(k+1)*p.n]=B
sw=np.tile(np.sqrt((BETA/DELTA)*(r/A)**2*vol/C),3)
V=make_operator(p,r,z,6,192,modes=np.array([0]),log_every=80)
M=(bs-V[0])*sw[:,None];f=p.incident(0,r,z).T.reshape(-1)*sw
u,_,rank,_=lstsq(M,f,lapack_driver='gelsy'); d=M@u-f
print('probe',len(f),M.shape,'rank',rank, 'res',np.linalg.norm(d), 'col-orth',np.linalg.norm(M.conj().T@d), flush=True)
s=svdvals(M);print('sigma_min',s[-1], 'sigma_max',s[0], 'cond',s[0]/s[-1], 'f_norm',np.linalg.norm(f),'time',time.time()-tic,flush=True)
np.savez_compressed('/mnt/data/qlens_r68_work/R68_M0_WEIGHTED_COLLOCATION_EXACT_BINARY64_INPUT.npz',M=M,f=f,u=u,d=d,nonphysical_certificate_scope=np.array('dyadic matrices are rounded numerical quadrature, not continuum Maxwell'))
