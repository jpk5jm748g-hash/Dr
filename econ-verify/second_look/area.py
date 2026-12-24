"""Theorem 67.31: price cuts paid by area, with the right to keep the old terms. And: what the Korean record says about the trial."""
import numpy as np
from scipy.stats import norm
rng=np.random.default_rng(55)
def fees():
    off=0;lose=0;w=1e9;keep=0
    for _ in range(3000):
        K=int(rng.integers(1,5));n=rng.integers(5,40,K);al=rng.uniform(.3,2,K);k=rng.uniform(.4,1.5,K);c=rng.uniform(.2,1);h=rng.uniform(0,.05)
        p=np.linspace(.02,6,6000);D=al[:,None]*np.exp(-k[:,None]*p);CS=D/k[:,None];Q=(n[:,None]*D).sum(0);G=c*Q+h*Q*Q/2   # classes with the same demand
        mono=(p*Q-G).argmax();fee=(n[:,None]*(CS-CS[:,[mono]])).sum(0);i=(p*Q-G+fee).argmax();off=max(off,abs(p[i]-(c+h*Q[i])))
        w=min(w,(p*Q-G+fee)[i]-(p*Q-G)[mono])
        # tastes that differ inside a class: everybody may keep the old terms
        a=al.mean()*np.exp(rng.normal(0,.4,300));old=a*np.exp(-k[0]*p[mono])/k[0];new=a*np.exp(-k[0]*p[i])/k[0];f=(new-old).mean();join=new-f>=old;keep+=join.mean();g=np.where(join,new-f,old)-old;lose+=(g<-1e-12).any()
    print('area fees: price less marginal cost, largest %.4f (grid step .001); seller at least as well off as a monopolist, smallest gain %.1e; markets with a losing customer %d; share that accepts when tastes differ %.2f'%(off,w,lose,keep/3000))
def korea():
    est={'nation':(.17,.25/1.96),'regions':(-.02,.135/1.96),'industries':(-.05,.175/1.96)}
    lr=lambda k,m:norm.pdf(est[k][0],m,est[k][1])/norm.pdf(est[k][0],0,est[k][1])
    for s,post in((0,.083),(.5,.083),(1,.033)):
        L=lr('nation',.11)*lr('regions',s*.11)*lr('industries',s*.11);o=post/(1-post)/L
        print('Korea: share of knowledge that stays %.1f: evidence for 0.11 against 0 by the factor %.2f (nation alone %.2f); chance needed after the record %.3f, before it %.3f'%(s,L,lr('nation',.11),post,o/(1+o)))
if __name__=='__main__':fees();korea()
