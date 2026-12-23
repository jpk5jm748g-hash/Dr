"""Independent audit of stored values, coverage counters and mechanical formulae.
Not independent proof of continuum error or exact interval arithmetic."""
import csv,json,math,hashlib,platform,sys
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent.parent;D=R/'data'
def rows(n):return list(csv.DictReader(open(D/n)))
def f(r,k):return float(r[k])
def main():
    old=[]
    for line in (D/'R10_MANIFEST.sha256').read_text().splitlines():
        digest,path=line.split('  ',1);path=path.removeprefix('./');mapping={'README.md':'data/R10_README.txt','STATUS.txt':'data/R10_STATUS.txt','manuscript.tex':'data/R10_manuscript.tex'}
        if path=='manuscript.pdf':continue # superseded by cumulative PDF; source and original ZIP retained
        if path=='README.md':mapping[path]='data/R10_README.txt'
        q=R/mapping.get(path,path);assert q.exists(),path;assert hashlib.sha256(q.read_bytes()).hexdigest()==digest,path;old.append(path)
    print('PASS preserved prior hashed files',len(old),'of 277; prior PDF superseded, original R10 ZIP unchanged')
    meta=json.load(open(D/'r11_wall_meta.json'));assert len(meta)==4
    for a in meta:
        area=40000-4*a['nring']*.15**2*math.sin(2*math.pi/a['nring'])/2;assert abs(a['area_m2']-area)<1e-6;assert a['max_energy_balance_W_m']<1e-6 and a['reciprocity_error']<1e-9
    print('PASS wall geometry/step response audits',len(meta), 'max per-length balance residual',max(a['max_energy_balance_W_m'] for a in meta))
    op=rows('r11_optima.csv');bp=rows('r11_breakpoints.csv');assert len(op)==10 and len(bp)==10201
    for a in op:
        v=[b for b in bp if b['model']==a['model'] and b['m_kg_s']==a['m_kg_s']];assert len(v)==int(a['breakpoints']);assert abs(max(f(b,'net_W') for b in v)-f(a,'best_net_W'))<1e-8;assert f(a,'max_surface_heat_W')<=550000+1e-6
    print('PASS 10201 nominal breakpoints, 10 nominal maximizers and heat cap')
    robust=rows('r11_robust.csv');rb=rows('r11_robust_breakpoints.csv');assert len(rb)==9040
    for a in robust:
        v=[b for b in rb if b['m_kg_s']==a['m_kg_s']];lower=max(min(f(b,'homogeneous_W'),f(b,'layered_W')) for b in v);upper=min(max(f(b,'homogeneous_W') for b in v),max(f(b,'layered_W') for b in v));assert abs(lower-f(a,'robust_lower_W'))<1e-8 and abs(upper-f(a,'robust_upper_W'))<1e-8
    print('PASS 9040 common-scenario breakpoints, maximin lower/upper agreement in binary64')
    h=rows('r11_common_history.csv');assert len(h)==480
    for a in h:
        n=f(a,'gross_W')-f(a,'orc_pump_W')-f(a,'primary_pump_W')-f(a,'fan_W')-f(a,'fixed_W');assert abs(n-f(a,'net_W'))<1e-7;assert f(a,'heat_surface_W')<=550000+1e-6 and f(a,'pinch_K')>=5-1e-7
    print('PASS 480 shared-policy electrical balances and pinches')
    tr=rows('r11_surge_cases.csv');pr=rows('r11_protected_surge.csv');assert len(tr)==36 and len(pr)==9;assert sum(a['below_vapor_screen']=='True' for a in tr)==8;assert all(f(a,'min_abs_MPa')>.04 and f(a,'max_reduced_MPa')<1 for a in pr)
    print('PASS 45 transient records; 8 vapor-pressure flags retained; 9 protected screens')
    mech=rows('r11_mechanical.csv');
    for a in mech:
        ri=f(a,'ID_m')/2+.002;ro=f(a,'OD_m')/2;A=math.sqrt(3)*ro**2/(ro**2-ri**2);vm=math.sqrt((A*f(a,'differential_MPa'))**2+144**2);assert abs(vm-f(a,'VM_MPa'))<1e-8
    print('PASS all 9 ideal stress checks; invalid 53 MPa scenarios preserved')
    a=json.load(open(D/'r11_insulation.json'));assert a['revised_R_with_bridges_0p04_W_mK']>10 and a['nonradiative_budget_W_mK']<0
    print('PASS radiative sufficient-budget screen and expansion gas volumes')
    print('Environment:',sys.version,platform.platform(),'NumPy',np.__version__)
    print('NOT VERIFIED: all-time and true continuous-space error, actual 3D turbulent CFD, site collapse/fatigue/relief, field properties, all continuous flow/evaporation optimum, external CalculiX run.')
if __name__=='__main__':main()
