"""Last check of Chapter 67: stocks on the way to the new prices (67.11), and the threshold of the trial for a whole doubling (67.30)."""
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm
rng=np.random.default_rng(1);over=0;w=0
for _ in range(2000):
    K=int(rng.integers(2,6));M=rng.normal(size=(K,K));S=M@M.T+.05*np.eye(K);x0=rng.normal(size=K)    # gap p-p*, dp/dt=-S gap
    e,V=np.linalg.eigh(S);t=np.r_[0,np.geomspace(1e-3,300,400)];P=(V*(V.T@x0))@np.exp(-np.outer(e,t));sh=P-x0[:,None]
    over+=(np.abs(sh).max(1)>np.abs(x0)+1e-9).any();w=max(w,np.linalg.norm(sh,axis=0).max()/np.linalg.norm(x0))
print('stocks: some good needs more on the way than at the end in %.2f of the cases; largest need relative to |p0-p*| %.3f (bound 2)'%(over/2000,w))
g,r,d,rho,sig,L=.025,.04,.15,.012,.287,8;q=(1+g)/(1+r);z=(1-d)/(1+g);t=np.arange(4000);S=1-z**np.maximum(t-L,0);lam=1.3
W=lambda e,x:(q**t*((1-sig)*((1+x*S)**e-1)-lam*rho*x)).sum()
e0,e1=brentq(lambda e:W(e,1e-6),.001,.5),brentq(lambda e:W(e,1.),.001,.5);T=15;C=6.4/2600*lam;K=lam*rho/(1-q);G=W(.11,1.)
pw=norm.cdf((norm.ppf(.95)+norm.ppf(.8))*(.11-e1)/(.11-e0)-norm.ppf(.95));f=((.11-e0)/(.11-e1))**2
print('trial: elasticity that repays a small step %.4f, a doubling %.4f; loss of a doubling at the first %.3f years of output; chance to find 0.11 with the same clusters %.2f, clusters needed for 0.80: %.2f times as many; needed chance %.4f and %.4f'%(e0,e1,-W(e0,1.),pw,f,(C+.05*q**T*K)/(pw*q**T*G+.05*q**T*K),(C+.05*q**T*K)/(.8*q**T*G+.05*q**T*K)))
