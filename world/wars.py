"""Test of four predictions on peace agreements. See PREDICTIONS.md."""
import urllib.request,io,numpy as np,pandas as pd
u='https://ucdp.uu.se/downloads/peace/ucdp-peace-agreements-222.xlsx'
d=pd.read_excel(io.BytesIO(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'one-ledger-research (academic use)'}),timeout=120).read()))
print(d.shape,list(d.columns)[:90])
t0=pd.to_datetime(d['pa_date'],errors='coerce');t1=pd.to_datetime(d['duration'],errors='coerce');e=pd.to_numeric(d['ended'],errors='coerce')
yrs=(t1-t0).dt.days/365.25;print('ended',e.value_counts().to_dict(),'end date known',int(((e==1)&yrs.notna()).sum()))
e=e.mask(e.isna()&d['duration'].isna()&d['c_duration'].isna(),0);print('after reading blanks as not ended',e.value_counts(dropna=False).to_dict(),'blank but with a comment on duration',int((e.isna()).sum()));e=e.fillna(0)
d['fail']=np.where((e==1)&(yrs<=5),1.,np.where((e==0)|((e==1)&(yrs>5)),0.,np.nan))
g=lambda c:(pd.to_numeric(d[c],errors='coerce')).where(lambda x:x>=0)
d['all_in']=(g('inclusive')==1).astype(float);d['pk']=(g('pko')==1).astype(float);d['worth']=((g('shagov')==1)|(g('shaloc')==1)|(g('regdev')==1)).astype(float);d['commission']=(g('co_impl')==1).astype(float)
d['full']=(g('pa_type')==1).astype(float);d['proc']=(g('pa_type')==3).astype(float);d['y']=t0.dt.year
a=d[(d.y<=2016)&d.fail.notna()].copy();a['late']=(a.y>=1996).astype(float);cl=a['conflict_id'].astype(str).values
P=['all_in','pk','worth','commission'];print('agreements',len(a),'conflicts',len(set(cl)),'failed within five years %d (%.1f percent)'%(a.fail.sum(),100*a.fail.mean()))
def logit(X,y):
    b=np.zeros(X.shape[1])
    for _ in range(60):
        p=1/(1+np.exp(-X@b));H=(X*(p*(1-p))[:,None]).T@X+1e-3*np.eye(len(b));s=np.linalg.solve(H,X.T@(y-p)-1e-3*b);b+=s
        if abs(s).max()<1e-9:break
    return b
y=a.fail.values;X=np.c_[a[P].values,a[['full','proc','late']].values,np.ones(len(a))];b=logit(X,y);rng=np.random.default_rng(1);cs=sorted(set(cl));ix={c:np.where(cl==c)[0] for c in cs};B=[]
for _ in range(4000):
    k=np.concatenate([ix[c] for c in rng.choice(cs,len(cs))])
    if 0<y[k].sum()<len(k):B.append(np.r_[logit(X[k],y[k])[:4],[ (y[k][X[k,j]==1].mean()-y[k][X[k,j]==0].mean()) if 0<X[k,j].sum()<len(k) else np.nan for j in range(4)]])
B=np.array(B)
for j,n in enumerate(P):
    m1,m0=y[X[:,j]==1],y[X[:,j]==0];q=np.nanpercentile(B[:,4+j],[2.5,97.5])*100
    print('%-11s with %3d fail %.1f%% | without %3d fail %.1f%% | difference %.1f points, 95%% range %.1f to %.1f | odds ratio with controls %.2f, range %.2f to %.2f, share of samples with the predicted sign %.3f'%(n,len(m1),100*m1.mean(),len(m0),100*m0.mean(),100*(m1.mean()-m0.mean()),*q,np.exp(b[j]),*np.exp(np.percentile(B[:,j],[2.5,97.5])),(B[:,j]<0).mean()))
s=a[P].sum(axis=1);print('number of the four present -> agreements, failed percent',[(int(k),int((s==k).sum()),round(100*y[s==k].mean(),1)) for k in sorted(s.unique())])
f=[];n=0
for _ in range(1000):
    pass
c=np.corrcoef(s,y)[0,1];tb=np.array([ (lambda k:np.corrcoef(s.values[k],y[k])[0,1])(np.concatenate([ix[c_] for c_ in rng.choice(cs,len(cs))])) for _ in range(4000)]);print('correlation of the number present with failure %.3f, 95%% range %.3f to %.3f'%(c,*np.nanpercentile(tb,[2.5,97.5])))
a[['conflict_id','y','fail']+P+['full','proc']].to_csv('results/wars_used.csv',index=False)
