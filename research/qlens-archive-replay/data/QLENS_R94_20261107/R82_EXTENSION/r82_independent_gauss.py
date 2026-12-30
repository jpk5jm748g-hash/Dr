#!/usr/bin/env python3
"""Independent (NOT certification) tensor Gauss crosscheck of R82 dual witness."""
import numpy as np, json
from pathlib import Path
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as cheb
from numpy.polynomial import Polynomial as P, Chebyshev as Ch
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent if (HERE.parent/'R81_EXTENSION').is_dir() else HERE/'QLENS_R81_20261106'
arr=np.load(ROOT/'R81_EXTENSION/R81_TE0_18x12_DUAL_REPAIRED.npz')['E_phi']
a=1/40.; L=1/100.; k2=(2*np.pi*30e9/299792458)**2
chi0=-0.5/(1+0.03j)
R=P([1.,-2.,1.])*(Ch.basis(2).convert(kind=P)(P([-1.,2.]))-P([0.4]))
Z=P([1.,0.,-2.,0.,1.])*P([1.,1j])
results=[]
for order in (32,48,64,80):
 u,wu=leggauss(order);x=(u+1)/2;wx=wu/2;y,wy=leggauss(order)
 X,Y=np.meshgrid(x,y,indexing='ij');weights=wx[:,None]*wy[None,:]
 t=2*X-1
 F=cheb.chebval2d(t,Y,arr)
 Fx=2*cheb.chebval2d(t,Y,cheb.chebder(arr,1,axis=0))
 Fxx=4*cheb.chebval2d(t,Y,cheb.chebder(arr,2,axis=0))
 Fyy=cheb.chebval2d(t,Y,cheb.chebder(arr,2,axis=1))
 HF=(4/a**2)*(X*Fxx+2*Fx)+(4/L**2)*Fyy+k2*(1+chi0*X)*F
 W=R(X)*Z(Y)
 LW=(4/a**2)*(X*R.deriv(2)(X)+2*R.deriv()(X))*Z(Y)+(4/L**2)*R(X)*Z.deriv(2)(Y)+k2*W
 N=np.sum(weights*X*np.conj(W)*HF)
 D=np.sum(weights*abs(LW)**2)
 results.append({'gauss_nodes_per_axis':order,'N_real':float(N.real),'N_imag':float(N.imag),'D':float(D),'quotient':float(abs(N)/np.sqrt(D))})
print(json.dumps(results,indent=2))
(HERE/'R82_INDEPENDENT_GAUSS.json').write_text(json.dumps({'scope':'floating-point independent diagnostic (not proof)','results':results},indent=2)+'\n')
