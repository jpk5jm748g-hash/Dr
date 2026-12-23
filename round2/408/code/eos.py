"""Isobutane reference EOS, Buecker & Wagner (2006), DOI 10.1063/1.1901687.
Numerical coefficients: CoolProp dev/fluids/IsoButane.json (retrieved 2026-11-24).
Independent implementation of Helmholtz formulas; SI mass-based h,s, molar density.
"""
import numpy as np
from scipy.optimize import root, brentq
from functools import lru_cache
R=8.314472; M=.0581222; TR=407.81; DR=3879.756788283995
N=np.array([2.0686820727966,-3.6400098615204,.51968754427244,.17745845870123,-.12361807851599,.045145314010528,.03047647996598,.75508387706302,-.85885381015629,.036324009830684,-.01954879945055,-.004445239290496,.004641076366646,-.071444097992825,-.080765060030713,.15560460945053,.0020318752160332,-.10624883571689,.039807690546305,.016371431292386,.00053212200682628,-.0078681561156387,-.0030981191888963])
D=np.array([1,1,1,2,3,4,4,1,1,2,7,8,8,1,2,3,3,4,5,5,10,2,6]); L=np.array([0]*7+[1]*6+[2]*8+[3]*2)
TEXP=np.array([.5,1,1.5,0,.5,.5,.75,2,2.5,2.5,1.5,1,1.5,4,7,3,7,3,1,6,0,6,13]); GN=np.array([-.042276036810382,-.0053001044558079]); GD=np.array([1,2]); GT=np.array([2,0]); BE=np.array([150,200]); EP=np.array([.85,1]); ET=np.array([10,10]); GA=np.array([1.16,1.13]); IP=np.array([4.94641014,4.09475197,15.6632824,9.73918122]); IT=np.array([.951277902,2.387895885,4.346904269,10.36885864])
def state(T,rho):
    d=rho/DR; t=TR/T
    dl=np.where(L>0,d**L,0.); u=N*d**D*t**TEXP*np.exp(-dl)
    g=GN*d**GD*t**GT*np.exp(-ET*(d-EP)**2-BE*(t-GA)**2)
    ar=u.sum()+g.sum(); ard=(u*(D-L*dl)).sum()+(g*(GD-2*ET*d*(d-EP))).sum() # d*dalpha/dd
    art=(u*TEXP).sum()+(g*(GT-2*BE*t*(t-GA))).sum() # t*dalpha/dt
    a0=np.log(d)+(11.60865546-17.6081648486994)+(-5.29450411+10.3134499204439)*t+3.05956619*np.log(t)+np.dot(IP,np.log(-np.expm1(-IT*t)))
    a0t=(-5.29450411+10.3134499204439)*t+3.05956619+np.dot(IP,IT*t/np.expm1(IT*t))
    p=rho*R*T*(1+ard); h=R*T/M*(1+ard+a0t+art); s=R/M*(a0t+art-a0-ar)
    return np.array([p,h,s,rho,(1+ard+a0+ar)])
@lru_cache(None)
def sat(T):
    th=1-T/407.817
    rl=DR*(1+np.dot([2.0418147224188545,.4363922893974425,1.915261424521202,-2.1807762762122045,1.068664850362356,-6.816247938174933],th**np.array([.356,.824,3.142,3.696,6.863,18.441])))
    rv=DR*np.exp(407.817/T*np.dot([-2.8656855559386294,.7330458189287201,-4.254613288675131,2.9956235180226516,-5.671641417558254,.14361022568133902],th**np.array([.37,.502,1.021,2.003,3.403,10.717])))
    def f(x):
        a,b=[state(T,r) for r in np.exp(x)]; return [(a[0]-b[0])/1e6,a[4]-b[4]]
    sol=root(f,np.log([rl,rv]),tol=1e-10); a,b=[state(T,r) for r in np.exp(sol.x)]
    assert np.max(np.abs(f(sol.x)))<1e-8 and a[3]>b[3]*1.2 and a[0]>0,(T,sol.message)
    return a,b

def tp(T,p,phase):
    # Only subcritical stable phase calls, within tested study domain.
    sl,sv=sat(float(T)); ps=sl[0]
    if abs(p-ps)<1e-5: return sl if phase=='L' else sv
    if phase=='L':
        assert p>ps-1e-5,(T,p,ps,phase)
        lo,hi=sl[3],DR*3.5
    else:
        assert p<ps+1e-5,(T,p,ps,phase)
        lo,hi=1e-6,sv[3]
    rho=brentq(lambda r:state(T,r)[0]-p,lo,hi,xtol=1e-8)
    return state(T,rho)

def flash(p,prop,target,Tsat):
    # p and Tsat must agree; used for saturation pressure at evaporator/condenser.
    sl,sv=sat(float(Tsat)); assert abs(sl[0]-p)<1e-3
    if sl[prop]<=target<=sv[prop]:
        x=(target-sl[prop])/(sv[prop]-sl[prop]); a=sl+(sv-sl)*x
        a[3]=1/((1-x)/sl[3]+x/sv[3]) # additive specific volumes, not densities
        return Tsat,a,x
    phase='L' if target<sl[prop] else 'V'
    lo,hi=(270.,Tsat) if phase=='L' else (Tsat,405.)
    t=brentq(lambda t:tp(t,p,phase)[prop]-target,lo,hi,xtol=1e-8)
    return t,tp(t,p,phase),0. if phase=='L' else 1.

def at_p(p,prop,target,Tlo,Thi,phase):
    t=brentq(lambda t:tp(t,p,phase)[prop]-target,Tlo,Thi,xtol=1e-8)
    return t,tp(t,p,phase)

if __name__=='__main__':
    for t,p,rl,rv in [(285.21737666375685,235918.66457981025,9746.103521252493,107.56213723994),(366.82032488300786,1762782.833157211,7631.165618112886,841.296714805156)]:
        a,b=sat(t); print(t,a,b, 'relative',a[0]/p-1,a[3]/rl-1,b[3]/rv-1)
