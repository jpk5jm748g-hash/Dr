"""Draw 20 of the 345 agreements by lot for blind coding. Rules in DRAW.md. Prints no outcome."""
import urllib.request,io,hashlib,numpy as np,pandas as pd,csv
from math import comb
SEED='New World Order, gap test, frame of 345 agreements, UCDP 22.2, drawn 2026-12-30'
u='https://ucdp.uu.se/downloads/peace/ucdp-peace-agreements-222.xlsx'
d=pd.read_excel(io.BytesIO(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'one-ledger-research (academic use)'}),timeout=120).read()))
t0=pd.to_datetime(d['pa_date'],errors='coerce');t1=pd.to_datetime(d['duration'],errors='coerce');e=pd.to_numeric(d['ended'],errors='coerce');yrs=(t1-t0).dt.days/365.25
e=e.mask(e.isna()&d['duration'].isna()&d['c_duration'].isna(),0).fillna(0)
d['fail']=np.where((e==1)&(yrs<=5),1.,np.where((e==0)|((e==1)&(yrs>5)),0.,np.nan));d['y']=t0.dt.year
a=d[(d.y<=2016)&d.fail.notna()].copy();print('frame',len(a),'conflicts',a.conflict_id.nunique())
print('columns',list(d.columns)[:45])
# rank by a hash that everybody can recompute from the published seed and the public id; one agreement per conflict
idc='paid' if 'paid' in a else 'pa_id' if 'pa_id' in a else a.columns[0]
a['h']=[hashlib.sha256((SEED+'|'+str(x)).encode()).hexdigest() for x in a[idc]]
a=a.sort_values('h');s=a.drop_duplicates('conflict_id').head(20)
q=a.drop_duplicates('conflict_id').iloc[20:60].sort_values('pa_date');q[['paid','conflict_id','pa_name','pa_date']].to_csv('results/draw60.csv',index=False)
name=[c for c in ('pa_name','conflict_name','gwno','region') if c in a]
s=s.sort_values('pa_date');print('id column',idc,'names',name)
with open('results/draw20.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['case','ucdp_id','conflict_id','agreement','signed'])
    for i,(_,r) in enumerate(s.iterrows(),1):
        n=r.get('pa_name','');w.writerow([i,r[idc],r['conflict_id'],n,str(r['pa_date'])[:10]]);print(i,r[idc],r['conflict_id'],n,str(r['pa_date'])[:10],r.get('actor_name',r.get('side_b','')))
# what 20 cases can show: a rank test (Mann-Whitney) of the coded gap against failure, by simulation
rng=np.random.default_rng(20261230)
def power(n,auc,p=.336,rel=1.,reps=4000):
    from statistics import NormalDist as N
    dlt=2**.5*N().inv_cdf(auc);k=0
    for _ in range(reps):
        y=rng.random(n)<p;m=y.sum()
        if m<2 or n-m<2:continue
        x=rng.normal(size=n)+dlt*y;x=x+rng.normal(size=n)*np.sqrt(x.var()*(1/rel-1))
        r=np.empty(n);r[np.argsort(x)]=np.arange(1,n+1);U=r[y].sum()-m*(m+1)/2;z=(U-m*(n-m)/2)/np.sqrt(m*(n-m)*(n+1)/12);k+=z>1.645
    return k/reps
print('power of a one-sided test at 5 percent; rows: true chance that a broken agreement had the larger gap; columns: number of cases; reliability of coding 0.8')
for auc in (.6,.7,.8,.9): print(auc,{n:round(power(n,auc,rel=.8),2) for n in (20,40,60,100,200)})
