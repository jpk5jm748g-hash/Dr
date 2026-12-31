"""Engineering audit: copper section, heat, heating rate and pulse limits of the devices, from the geometry of hover_control.py."""
import json,math,re
import numpy as np
import importlib.util,sys
src=open('hover_control.py').read();src='\n'.join(l for l in src[:src.index('DEV=dict')].split('\n') if 'scipy' not in l)
g={};exec(src,g)
rho,dm,cp,mu=1.72e-8,8960.,385.,4e-7*math.pi;out={}
def length(pts):return float(np.linalg.norm(np.diff(np.vstack([pts,pts[:1]]),axis=0),axis=1).sum())
def loops(o):
    # comb((n,(q,dl)),...) returns concatenated q,dl with weights ; total |NI| length for unit current
    q,dl=o;return float(np.linalg.norm(dl,axis=1).sum())
geo=dict(A=g['comb']((1,g['P']),(-1,g['Q'])),B=g['comb']((1,g['loop'](.12,.04,'z')),(-1,g['loop'](.12,-.04,'z'))),CDE=g['full'](1))
AT=dict(A=14863,B=1048,CDE=5749)
try:geo['N']=g['comb']((1,g['loop'](.17,g['hg'],'z')),(-1,g['loop'](.17,-g['hg'],'z')));AT['N']=2046
except KeyError:geo['N']=g['comb']((1,g['loop'](.17,.0736,'z')),(-1,g['loop'](.17,-.0736,'z')));AT['N']=2046
for k,o in geo.items():
    l=loops(o);r={'length':l}
    for J in(2e6,4e6):r[f'P{int(J/1e6)}']=rho*J*AT[k]*l;r[f'm{int(J/1e6)}']=dm*AT[k]*l/J;r[f'area{int(J/1e6)}']=AT[k]/J*1e6
    out[k]=r;print(k,r)
rate=lambda J:rho*J*J/(dm*cp)          # K/s without heat flow
out['rate']={'E_seam':rate(24.47e6),'E_mean':rate(59.68/107.67*24.47e6),'linked_per_g1':rate(22.7/7e-8),'linked_t60K':60/rate(22.7/7e-8),'J_linked':22.7/7e-8}
# nested windings: 1 mT at the payload, r=115 mm, radii 100,130,190, copper 2 mm
a=np.array([.1,.13,.19]);b=a**3;s=(a[0]/.115)**3
for nm,f in(('radial',1-s),('tangential',1+s/2)):
    U1=1e-3/f;U=np.array([U1,-U1*(b[2]-b[0])/(b[2]-b[1]),U1*(b[1]-b[0])/(b[2]-b[1])]);P=(rho/2e-3*6*math.pi*a*a*U*U/mu**2)
    out['nest_'+nm]={'K':(1.5*abs(U)/mu).tolist(),'J':(1.5*abs(U)/mu/2e-3).tolist(),'P':float(P.sum())}
for nm,ga in(('proton',2.675e8),('electron',1.761e11)):
    B=ga*1e-3;w=B/40;out['spin_'+nm]={'B':B,'w':w,'T':1.5*math.pi/w,'ret':(B*.19/3e8)**2 if 0 else (w*.19/3e8)**2,'skin':math.sqrt(2*rho/(mu*w))}
# ten tonne: block count, stored charge
out['ten']={'V':1e4/7500,'blocks_100mm':1e4/7500/1e-3,'P':1.455*(219.27**2+59.68**2)}
# remanent ball: reverse field Br/3 against coercivity
out['demag']={'ball':1.315/3,'Hcj':1.2}
# voltage to follow one g at 10 Hz, C/D ring
r=geo['CDE'];R=out['CDE']['length']/4/math.pi;N=392;Lr=mu*N*N*R*(math.log(8*R/.03)-2);out['L_CD']={'R':R,'L':Lr,'V':14.7*2*math.pi*10*Lr}
print('RESULT',json.dumps(out))
