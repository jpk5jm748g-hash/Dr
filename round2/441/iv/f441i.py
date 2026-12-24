import json,sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from c441i import *
P=json.load(open('d441i_pos.json')); M=json.load(open('d441i_neg.json')); assert P['ok'] and M['ok']
Clo=V(P['C']); Chi=V(M['C'])
f2lo=Dm(M['phi2'][0]); f2hi=Dm(P['phi2'][1]); f1lo=Dm(P['phi1'][0]); f1hi=Dm(M['phi1'][1])
E2lo=(Clo+K*(n(f2lo)+p(f2lo))).sqrt().lo; E2hi=(Chi+K*(n(f2hi)+p(f2hi))).sqrt().hi
E1lo=(Clo+K*(n(f1hi)+p(f1hi))).sqrt().lo; E1hi=(Chi+K*(n(f1lo)+p(f1lo))).sqrt().hi
Emlo=(Clo+K*ni*2).sqrt().lo; Emhi=(Chi+K*ni*2).sqrt().hi
print("phi2* in (%.13f, %.13f)  phi1* in (%.13f, %.13f)"%(f2lo,f2hi,f1lo,f1hi))
print("E donor edge in [%.4f, %.4f]; acceptor edge [%.4f, %.4f]; min core [%.4f, %.4f]"%(E2lo,E2hi,E1lo,E1hi,Emlo,Emhi))
assert E2lo>E1hi; print("max core |E| attained at donor edge, in [%.3f, %.3f] V/m"%(E2lo,E2hi))
print("core margins: %.3e m, %.3e m"%(float(Dm(P['core'][0])-Lc),float(Lc-Dm(M['core'][1]))))
T=os.environ.get("T441","150")
json.dump(dict(T=T,certified=True,C=[P['C'],M['C']],Emax=[str(E2lo),str(E2hi)],E_acceptor=[str(E1lo),str(E1hi)],
               core_margins=[str(Dm(P['core'][0])-Lc),str(Lc-Dm(M['core'][1]))],rigour='interval (50-digit decimal, directed rounding)'),
          open('f441i_T%s.json'%T,'w'),indent=1)
