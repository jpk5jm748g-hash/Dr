"""World calculations: CEPII BACI goods trade 2024, World Bank poverty and development data."""
import numpy as np,json,urllib.request,zipfile,io,csv,re,sys,time
def get(u,t=5):
    for k in range(t):
        try:return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'one-ledger-research (academic use)'}),timeout=240).read()
        except Exception as e:print('retry',u[:110],e,flush=True);time.sleep(5*(k+1))
# World Bank
W={};meta=json.loads(get('https://api.worldbank.org/v2/country?format=json&per_page=400'))[1]
for m in meta:
    if m['region']['id']!='NA':W[m['id']]=dict(name=m['name'],region=m['region']['value'],inc=m['incomeLevel']['id'])
ind=dict(gni='NY.GNP.PCAP.CD',gdp='NY.GDP.MKTP.CD',pop='SP.POP.TOTL',mil='MS.MIL.XPND.GD.ZS',rd='GB.XPD.RSDV.GD.ZS',acc='FX.OWN.TOTL.ZS',rem='BX.TRF.PWKR.DT.GD.ZS',intr='GC.XPN.INTP.RV.ZS',old='SP.POP.65UP.TO.ZS',rent='NY.GDP.TOTL.RT.ZS',gini='SI.POV.GINI',tax='GC.TAX.TOTL.GD.ZS',birth='SP.REG.BRTH.ZS',une='SL.UEM.TOTL.ZS',tds='DT.TDS.DECT.EX.ZS',grow='NY.GDP.PCAP.KD.ZG')
for k,c in ind.items():
    j=json.loads(get('https://api.worldbank.org/v2/country/all/indicator/%s?format=json&per_page=20000&mrnev=1'%c))
    m=0
    for r in (j[1] if len(j)>1 and j[1] else []):
        if r['countryiso3code'] in W and r['value'] is not None:W[r['countryiso3code']][k]=(r['value'],r['date']);m+=1
    print(k,m,flush=True)
j=json.loads(get('https://api.worldbank.org/v2/country/all/indicator/NY.GDP.MKTP.CD?format=json&per_page=20000&date=2022:2024'))
for r in sorted(j[1],key=lambda r:r['date']):
    if r['countryiso3code'] in W and r['value']:W[r['countryiso3code']]['gdp24']=r['value']
pl={}
for q in('NY.GDP.MKTP.CD','NY.GDP.MKTP.PP.CD'):
    j=json.loads(get('https://api.worldbank.org/v2/country/all/indicator/%s?format=json&per_page=20000&date=2021'%q))
    pl[q]={r['countryiso3code']:r['value'] for r in j[1] if r['value']}
for c in W:
    if c in pl['NY.GDP.MKTP.CD'] and c in pl['NY.GDP.MKTP.PP.CD']:W[c]['plr']=pl['NY.GDP.MKTP.CD'][c]/pl['NY.GDP.MKTP.PP.CD'][c]
best=None
for y in(2026,2025,2024,2023):
    try:
        q=get('https://api.worldbank.org/pip/v1/pip?country=all&year=%d&povline=3&fill_gaps=true&ppp_version=2021&format=csv'%y,2)
        rr=list(csv.DictReader(io.StringIO(q.decode())))
        if len(rr)>100:best=(y,rr);break
        print(y,len(rr),q[:200])
    except Exception as e:print(y,e)
if best:
    y,rr=best;print('PIP year',y,len(rr),list(rr[0])[:45]);nat={}
    for r in rr:
        c=r['country_code']
        if c not in nat or r.get('reporting_level')=='national':nat[c]=r
    fl=lambda x:float(x) if x not in('','NA',None) else np.nan
    P=[];
    for c,r in nat.items():
        h,g,p=fl(r['headcount']),fl(r['poverty_gap']),fl(r.get('reporting_pop') or r.get('pop'))
        if c in W and not np.isnan(h):
            W[c]['pov']=(h,g,p,y);P.append((c,h,g,p,W[c].get('plr',np.nan)))
    a=np.array([x[1:] for x in P]);a[np.isnan(a[:,3]),3]=np.nanmedian(a[a[:,0]>.05,3])
    print('poor %.0f million of %.0f; gap %.1f billion PPP dollars of 2021, %.1f billion at market prices of 2021'%((a[:,0]*a[:,2]).sum()/1e6,a[:,2].sum()/1e6,(a[:,1]*a[:,2]).sum()*3*365/1e9,(a[:,1]*a[:,2]*a[:,3]).sum()*3*365/1e9))
    for q in(.03,.1,.25):
        s=a[:,0]>q;print('countries with more than %.0f percent poor: %d, population %.0f million, hold %.1f percent of the poor; three dollars for everybody there %.0f billion at market prices; their gap %.1f'%(100*q,s.sum(),a[s,2].sum()/1e6,100*(a[s,0]*a[s,2]).sum()/(a[:,0]*a[:,2]).sum(),(a[s,2]*a[s,3]).sum()*3*365/1e9,(a[s,1]*a[s,2]*a[s,3]).sum()*3*365/1e9))
json.dump(W,open('results/wb.json','w'),indent=0)
