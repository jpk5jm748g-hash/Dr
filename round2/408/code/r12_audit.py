"""Independent replay and ledger checks for R12, not a formal interval verifier."""
import csv,json,hashlib,platform,sys,math
from pathlib import Path
import numpy as np
import scipy
import r10_plant as p
from r11_integrity import surge
from r11_optimize import model
from r12_integrity import network
from r12_opt import prep,evaluate
D=p.DATA;ROOT=p.ROOT

def read(n):return list(csv.DictReader(open(D/n)))

def main():
 checks=[]
 def check(name,ok,detail):
  checks.append(dict(name=name,passed=bool(ok),detail=str(detail)));assert ok,(name,detail)
 # Original R11 record hashes: archive superseded roots; retain earlier original PDF in original R11 ZIP.
 manifest=D/'R11_MANIFEST.sha256';n=0
 for line in manifest.read_text().splitlines():
  h,rel=line.split(maxsplit=1);rel=rel.strip().lstrip('*').removeprefix('./')
  if rel=='manuscript.pdf':continue
  fp=D/('R11_'+rel) if rel in ['README.md','STATUS.txt','manuscript.tex'] else ROOT/rel
  assert hashlib.sha256(fp.read_bytes()).hexdigest()==h,(rel,fp);n+=1
 check('R11 prior manifest non-PDF records',n==332,n)
 opt=json.load(open(D/'r12_opt.json'));rows=read('r12_flow_search.csv');check('search count',len(rows)==31 and sum(int(r['n_return_points']) for r in rows)==4228,len(rows))
 hist=read('r12_dispatch_history.csv');check('dispatch history energy/pinch',len(hist)==960 and max(abs(float(r['ledger_W'])) for r in hist)<1e-7 and min(float(r['pinch_K']) for r in hist if r['pinch_K'])>=5-1e-7 and max(float(r['heat_surface_W']) for r in hist)<=550000+1e-6,len(hist))
 # Reconstruct the expanded stored menu; independently replay exergy maxima.
 z=np.load(D/'r12_menu.npz');idx=np.r_[0,np.cumsum(z['lengths'])];cc=[]
 import study as s
 for i,t in enumerate(z['te']):cc.append(dict(te=float(t),qin=float(z['qin'][i]),qout=float(z['qout'][i]),wt=float(z['wt'][i]),wp=float(z['wp'][i]),denom=z['den'][idx[i]:idx[i+1]],bt=z['bt'][idx[i]:idx[i+1]],pe=s.sat(float(t))[0][0],pc=s.sat(303.15)[0][0]))
 menu=prep(cc);names=['wall_64_240','wall_48_240_layered'];ex=[];hs=[];old=p.unbounded;oldC=p.CYC.copy();p.CYC[30]=cc
 for key,name in zip(['hom_exergy_pct','layer_exergy_pct'],names):
  row=opt['search'][key];m=row['m_kg_s'];g=np.load(D/(name+'.npz'))['G'];gg=[np.load(D/(nm+'.npz'))['G'] for nm in names];zmod=model(g,m);l=max(model(a,m)[3] for a in gg);xx=np.linspace(l,4,row['n_return_points']);val,Q,E=evaluate(zmod,m,xx,menu);j=np.argmax(val/E);p.unbounded=lambda st,k,cv:(g,0.);a,h=p.run('exergy_'+name,steps=240,ax=16,m=m,ret=328.15+xx[j],cap_W=None);check(key+' direct replay',abs(100*a['surface_exergy_efficiency']-row[key])<1e-8,a['surface_exergy_efficiency']);ex.append(a);hs.extend(h)
 p.CYC=oldC;p.unbounded=old;p.writecsv('r12_exergy_replay.csv',ex);p.writecsv('r12_exergy_history.csv',hs)
 # Same mesh/time/return and same cap as the thicker alternative (R9 finite menu).
 G=np.load(D/'wall_48_240.npz')['G'];p.unbounded=lambda st,k,cv:(G,0.);ref,h=p.run('matched_R11_48',steps=240,ax=16,m=14,ret=330.29359377207535,cap_W=550000);p.unbounded=old;p.writecsv('r12_alt_reference_summary.csv',[ref]);p.writecsv('r12_alt_reference_history.csv',h)
 # Cross-check symmetric special case of new MOC against inherited implementation.
 a,h=network(14,1200,30,25,'return_close',asym=False,duration=90.);b,h0=surge(14,1200,30,25,duration=90.);e=max(np.max(abs(h[:,0]-h0[:,0])),np.max(abs(h[:,1]-h0[:,1])),np.max(abs(h[:,2]-h0[:,2])),np.max(abs(h[:,-2:]-h0[:,-2:])));check('symmetric MOC regression',e<1e-5,e)
 raw=np.load(D/'r12_network_history.npz');rows=read('r12_network_cases.csv');check('33 network histories',len(raw.files)==len(rows)==33 and sum(len(raw[k]) for k in raw.files)==188756,len(rows))
 for r,key in zip(rows,raw.files):
  h=raw[key];assert abs(h[:,-2].min()/1e6-float(r['min_abs_MPa']))<1e-12 and abs(h[:,-1].max()/1e6-float(r['max_abs_MPa']))<1e-12
 check('network extrema and vapor stop',sum(r['vapor_screen_fail']=='True' for r in rows)==3 and min(float(r['min_abs_MPa']) for r in rows if float(r['close_s'])==30)>.4,'3 stopped; all selected 30 s cases above 0.4 MPa')
 for r in read('r12_pressure_alternative.csv'):assert float(r['stress_MPa'])<=float(r['allowable_MPa']) and float(r['ideal_limit_MPa'])>53
 check('ideal pressure screen',True,'3/3; no collapse qualification')
 # Check analytic vertical integration against direct quadrature for both orientations.
 from scipy.integrate import quad
 for down in [True,False]:
  for Tin in [330.,336.]:
   C=10*14*p.CP;grad=.03 if down else -.03;base=p.BASE if down else p.BASE+.03*p.D;D0=p.D;x=D0/C;phi=-np.expm1(-x)/x;avg=base+grad*(D0/2-C)+(Tin-base+grad*C)*phi
   exact=quad(lambda t:base+grad*(t-C)+(Tin-base+grad*C)*np.exp(-t/C),0,D0,epsabs=1e-9)[0]/D0;assert abs(avg-exact)<1e-9
 check('vertical buoyancy integration',True,'four quadrature comparisons')
 for nz in [8,16]:
  K=np.load(D/f'r12_axial_coupled3d_{nz}.npz')['G'];M=np.load(D/f'r12_axial_modes_{nz}.npz')['Gmodal'];assert np.max(abs(K-K.transpose(0,2,1)))<1e-9;assert np.min(np.linalg.eigvalsh(K[-1]))>0;assert np.max(abs(M[:,0]-np.load(D/'wall_32_120.npz')['G']))<1e-9
 check('3D modal reciprocity, PSD, zero mode',True,'8 and 16 axial slices')
 hh=read('r12_axial3d_history.csv');check('3D history balance',len(hh)==480 and max(abs(float(r['ledger_W'])) for r in hh)<1e-7,len(hh))
 # Source and execution environment records.
 report={'tests':checks,'environment':{'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'scipy':scipy.__version__},'limits':'No interval arithmetic, no actual RANS CFD or nonlinear FEA; public workflow execution unconfirmed.'};(D/'r12_audit.json').write_text(json.dumps(report,indent=2));(D/'verification_R12.txt').write_text('\n'.join(f"PASS | {a['name']} | {a['detail']}" for a in checks)+'\n'+report['limits']+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
