# driver: certify the sign of h(C)=tau_core(C)-Lc at C and enclose phi1(C), phi2(C) (interval re-run of d441.py)
import sys, json, time, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from c441i import *
Cs=sys.argv[1]; want=sys.argv[2]
fl={}
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'e441g.py')).read().split("for C in")[0].replace("M=4000","M=200000"),fl)
C=Dm(Cs); Cf=float(Cs)
g2=fl['ph2'](Cf); g1=fl['ph1'](Cf)
s2=(fl["tauD"](g2+1e-10,Cf)-fl["tauD"](g2-1e-10,Cf))/2e-10
s1=(fl["tauA"](g1+1e-10,Cf)-fl["tauA"](g1-1e-10,Cf))/2e-10
print("float guesses phi2=%.12f phi1=%.12f"%(g2,g1),flush=True)
def enclose(fun,g,slope,term_lo,term_hi,decreasing):
    delta=Dm(2e-13)/Dm(abs(slope))*6
    for it in range(6):
        a=Dm(repr(g))-delta; b=Dm(repr(g))+delta
        if decreasing:
            ra=fun(a,C,term_lo); rb=fun(b,C,term_hi); ok=ra[0]>d and rb[1]<d
        else:
            ra=fun(a,C,term_hi); rb=fun(b,C,term_lo); ok=ra[1]<d and rb[0]>d
        print("  try delta=%.3e ok=%s"%(delta,ok),flush=True)
        if ok: return a,b
        delta*=3
    raise SystemExit("enclosure failed")
t=time.time()
a2,b2=enclose(tauD,g2,s2,phR_lo,phR_hi,True)
a1,b1=enclose(tauA,g1,s1,phL_hi,phL_lo,False)
print(" phi2 in (%s, %s)\n phi1 in (%s, %s)  [%.1fs]"%(a2,b2,a1,b1,time.time()-t),flush=True)
if want=='pos':
    lo,hi=tauC(b1,a2,C); ok=lo>Lc; print(" core time lower %s  > Lc=%s : %s"%(lo,Lc,ok))
else:
    lo,hi=tauC(a1,b2,C); ok=hi<Lc; print(" core time upper %s  < Lc=%s : %s"%(hi,Lc,ok))
json.dump(dict(C=Cs,want=want,ok=bool(ok),phi2=[str(a2),str(b2)],phi1=[str(a1),str(b1)],core=[str(lo),str(hi)]),open('d441i_%s.json'%want,'w'),indent=1)
print(" total %.1fs"%(time.time()-t))
