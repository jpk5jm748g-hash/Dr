# driver: certify sign of h(C)=tau_core(C)-Lc at a given C and enclose phi1(C), phi2(C)
import sys, json, time
Cs=sys.argv[1]; want=sys.argv[2]   # want 'pos' (C_lo) or 'neg' (C_hi)
src=open('c441.py').read().split("if __name__")[0]; exec(src)
# float guesses
import numpy as np
fl={}
exec(open('e441g.py').read().split("for C in")[0].replace("M=4000","M=200000"),fl)
C=Dm(Cs); Cf=float(Cs)
g2=fl['ph2'](Cf); g1=fl['ph1'](Cf)
s2=(fl["tauD"](g2+1e-10,Cf)-fl["tauD"](g2-1e-10,Cf))/2e-10
s1=(fl["tauA"](g1+1e-10,Cf)-fl["tauA"](g1-1e-10,Cf))/2e-10
print("float guesses phi2=%.12f slope %.4e  phi1=%.12f slope %.4e"%(g2,s2,g1,s1),flush=True)
def enclose(fun,g,slope,term_lo,term_hi,decreasing):
    # find a<phi<b with certified one-sided time comparisons
    delta=Dm(2e-13)/Dm(abs(slope))*6   # aim: shift >> quadrature gap (~2e-13 m)
    for it in range(6):
        a=Dm(repr(g))-delta; b=Dm(repr(g))+delta
        if decreasing:   # tau decreasing in phi: need tau_lo(a)>d (so phi>a) and tau_hi(b)<d
            ra=fun(a,C,term_lo); rb=fun(b,C,term_hi)
            ok=ra[0]>d and rb[1]<d
        else:            # tau increasing: need tau_hi(a)<d (phi>a) and tau_lo(b)>d (phi<b)
            ra=fun(a,C,term_hi); rb=fun(b,C,term_lo)
            ok=ra[1]<d and rb[0]>d
        print("  try delta=%.3e ok=%s ra=%s rb=%s"%(delta,ok,(float(ra[0]),float(ra[1])),(float(rb[0]),float(rb[1]))),flush=True)
        if ok: return a,b
        delta*=3
    raise SystemExit("enclosure failed")
t=time.time()
# phi_R / phi_L terminal: longer time for larger phiR (lo for lower bound, hi for upper)
a2,b2=enclose(tauD,g2,s2,phR_lo,phR_hi,True)
# acceptor: time to go from phiL up to phi1; larger |phiL| -> longer: lower bound uses phL_hi
a1,b1=enclose(tauA,g1,s1,phL_hi,phL_lo,False)
print(" phi2 in (%s, %s)\n phi1 in (%s, %s)  [%.1fs]"%(a2,b2,a1,b1,time.time()-t),flush=True)
if want=='pos':
    lo,hi=tauC(b1,a2,C); ok=lo>Lc; print(" core time lower %s  > Lc=%s : %s"%(lo,Lc,ok))
else:
    lo,hi=tauC(a1,b2,C); ok=hi<Lc; print(" core time upper %s  < Lc=%s : %s"%(hi,Lc,ok))
E2lo=(C+K*(n(a2)+p(a2))).sqrt(); E2hi=(C+K*(n(b2)+p(b2))).sqrt()
E1lo=(C+K*(n(b1)+p(b1))).sqrt(); E1hi=(C+K*(n(a1)+p(a1))).sqrt()
json.dump(dict(T=str(T),C=Cs,want=want,ok=bool(ok),phi2=[str(a2),str(b2)],phi1=[str(a1),str(b1)],
   E2=[str(E2lo),str(E2hi)],E1=[str(E1lo),str(E1hi)]),open('d441_%s.json'%want,'w'),indent=1)
print(" E2 range at this C [%.4f, %.4f], E1 [%.4f, %.4f]; total %.1fs"%(E2lo,E2hi,E1lo,E1hi,time.time()-t))
