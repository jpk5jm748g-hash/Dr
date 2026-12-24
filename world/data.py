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
# Trade: CEPII BACI, HS22, 2024, thousand dollars
z=zipfile.ZipFile(io.BytesIO(get('https://www.cepii.fr/DATA_DOWNLOAD/baci/data/BACI_HS22_V202601.zip')));print(z.namelist())
cc={r['country_code']:r for r in csv.DictReader(io.TextIOWrapper(z.open([n for n in z.namelist() if 'country' in n][0]),encoding='utf-8'))}
import collections
tot=collections.defaultdict(float);prod=collections.defaultdict(lambda:collections.defaultdict(float));imp=collections.defaultdict(lambda:collections.defaultdict(float))
crit={'chips':('8541','8542'),'magnets':('850511',),'rare earths':('2846','280530'),'lithium':('283691','282520'),'cobalt':('8105','2822','2605'),'graphite':('2504','380110'),'batteries':('850760',),'solar cells':('854142','854143'),'crude oil':('2709',),'gas':('2711',),'wheat':('1001',),'rice':('1006',),'potash':('3104',),'antibiotics':('2941',),'vaccines':('300241',)}
cr={c:collections.defaultdict(float) for c in crit};pre=sorted({len(p) for v in crit.values() for p in v})
look={p:c for c,v in crit.items() for p in v}
rd=csv.reader(io.TextIOWrapper(z.open([n for n in z.namelist() if 'Y2024' in n][0])));next(rd)
for t,i,j,k,v,q in rd:
    v=float(v);k=k.strip().zfill(6);tot[i,j]+=v;imp[j,k][i]+=v
    for L in pre:
        c=look.get(k[:L])
        if c:cr[c][i]+=v
iso=lambda c:'TWN' if c=='490' else cc[c]['country_iso3']
nm={iso(c):cc[c]['country_name'] for c in cc}
for c in cr:
    x=sorted(cr[c].items(),key=lambda r:-r[1]);T=sum(cr[c].values());print('product',c,'%.0f bn; exporters'%(T/1e6),', '.join('%s %.0f'%(iso(a),100*b/T) for a,b in x[:3]),'HHI %.2f'%sum((b/T)**2 for a,b in x),flush=True)
dep=collections.defaultdict(lambda:[0.,0.,0.,collections.defaultdict(float)])
for (j,k),d in imp.items():
    T=sum(d.values());a,m=max(d.items(),key=lambda r:r[1]);r=dep[j];r[0]+=T
    if m>.7*T:r[1]+=T;r[3][iso(a)]+=T
gd={c:W[c]['gdp24'] for c in W if 'gdp24' in W[c]};gd['TWN']=780e9;W['TWN']=dict(name='Taiwan',region='East Asia & Pacific',inc='HIC',gdp24=780e9)
C=[c for c in gd if any(iso(a)==c for a in cc) and gd[c]>2e8];n=len(C);ix={c:k for k,c in enumerate(C)};M=np.zeros((n,n))
for (i,j),v in tot.items():
    if iso(i) in ix and iso(j) in ix:M[ix[iso(i)],ix[iso(j)]]+=v*1e3
va=np.array([gd[c] for c in C]);bt=.5;Y=va/bt;ex=M.sum(1);im=M.sum(0);own=np.maximum(Y-ex,.05*Y);print('countries',n,'GDP %.1f trillion, goods trade %.1f trillion; own purchases set to the floor of 5 percent in'%(va.sum()/1e12,M.sum()/1e12),[C[k] for k in range(n) if Y[k]-ex[k]<.05*Y[k]])
np.fill_diagonal(M,own);Y=M.sum(1);va=bt*Y;Xd=M.sum(0);pi=M/Xd;beta=np.full(n,bt);eps=5.;Inc=Xd-(1-beta)*Y;Def=Inc-va
def solve(t):
    w=np.ones(n);P=np.ones(n);lab=va
    for it in range(4000):
        for _ in range(4):c=w**beta*P**(1-beta);P=((pi*((c[:,None]*(1+t))**-eps)).sum(0))**(-1/eps)
        c=w**beta*P**(1-beta);pn=pi*((c[:,None]*(1+t)/P)**-eps);rev=(t/(1+t)*pn).sum(0);Yn=lab*w/beta;inc=w*lab+Def*(w@lab)/lab.sum();Xn=((1-beta)*Yn+inc)/(1-rev)
        g=((pn/(1+t)*Xn).sum(1))/Yn;w=w*g**.35;w/=(w@lab)/lab.sum()
        if np.abs(g-1).max()<1e-9:break
    return (inc+rev*Xn)/P/Inc-1,it
z0,_=solve(np.zeros((n,n)));print('no change check',np.abs(z0).max(),flush=True)
aut=1-np.diag(pi)**(1/(eps*beta));tau=.10;d=.95;rows=[];mx=0
for i in range(n):
    t=np.zeros((n,n));t[:,i]=tau;t[i,i]=0;a,k1=solve(t);t[i,:]=tau;t[i,i]=0;b,k2=solve(t);mx=max(mx,k1,k2)
    G,Los=a[i],np.delete(a*Inc,i).sum();Wr=-b[i];T=0
    if G>0:T=-1 if (Wr<=0 or G>Wr*d/(1-d)) else int(np.ceil(np.log(1-G*(1-d)/(d*Wr))/np.log(d)))
    rows.append((G,Los,b[i],T))
print('largest number of steps',mx)
t=np.full((n,n),tau);np.fill_diagonal(t,0);al,_=solve(t);res={}
for i,c in enumerate(C):
    e=M[i].copy();e[i]=0;m=M[:,i].copy();m[i]=0
    # others' loss if this country is cut off from trade (war or blockade): trade costs without bound
    r=dep[[k for k in cc if iso(k)==c][0]]
    f=lambda v:[(C[k],v[k]/v.sum()) for k in np.argsort(-v)[:3]] if v.sum()>0 else []
    res[c]=dict(name=nm.get(c,c),gdp=gd[c]/1e9,own=pi[i,i],autarky=aut[i],exp=e.sum()/1e9,impo=m.sum()/1e9,cust=f(e),supp=f(m),G=rows[i][0]*Inc[i]/1e9,Gp=rows[i][0],others=rows[i][1]/1e9,war=rows[i][2],T=rows[i][3],allwar=al[i],one=r[1]/max(r[0],1e-9),onefrom=sorted(((a,b/max(r[1],1e-9)) for a,b in r[3].items()),key=lambda x:-x[1])[:3])
def cutoff(i): # exact: remove all trade of country i
    global pi,Xd
    p0=pi.copy();q=pi.copy();q[i,:]=0;q[:,i]=0;q[i,i]=p0[i,i]
    w=np.ones(n);P=np.ones(n);lab=va
    D=Def.copy();D[i]=0;D-=np.where(np.arange(n)==i,0,1)*D.sum()*np.where(np.arange(n)==i,0,va)/(va.sum()-va[i])
    for it in range(4000):
        for _ in range(4):c=w**beta*P**(1-beta);P=((q*(c[:,None]**-eps)).sum(0))**(-1/eps)
        c=w**beta*P**(1-beta);pn=q*((c[:,None]/P)**-eps);Yn=lab*w/beta;inc=w*lab+D;Xn=(1-beta)*Yn+inc;g=(pn*Xn).sum(1)/Yn;g[i]=1;w=w*g**.35;o=np.arange(n)!=i;w[o]/=(w[o]@lab[o])/lab[o].sum()
        if np.abs(g-1).max()<1e-8:break
    ch=(inc/P)/Inc-1-(D-Def)/Inc;ch[i]=0;return ch*Inc
for i,c in enumerate(C):
    if va[i]>2e9:
        l=-cutoff(i);l[i]=0;k=np.argsort(-l)[:3];res[c]['cut']=l.sum()/1e9;res[c]['cutby']=[(C[x],l[x]/1e9) for x in k]
g=np.array([r[0]*Inc[i] for i,r in enumerate(rows)]);l=np.array([r[1] for r in rows])
print('tariff of 10 percent on all goods by one country: own gain positive in %d of %d; world loses in %d; median of others loss over own gain %.2f'%((g>0).sum(),n,(g+l<0).sum(),np.median((-l/g)[g>0])))
print('all countries at 10 percent: world loses %.3f percent, %.0f billion; %d countries gain'%(-100*(al*Inc).sum()/Inc.sum(),-(al*Inc).sum()/1e9,(al>0).sum()))
print('truce lengths 0,1,2..',np.bincount([r[3] for r in rows if r[3]>=0]),'never enough',[C[i] for i,r in enumerate(rows) if r[3]<0])
print('cost of no trade: median %.1f percent, largest'%(100*np.median(aut)),[(C[k],round(100*aut[k],1)) for k in np.argsort(-aut)[:6]])
x=np.array([[res[c]['one'],res[c]['impo']] for c in C]);print('share of goods imports from products with one supplier above 70 percent: world %.1f percent, median country %.1f'%(100*(x[:,0]*x[:,1]).sum()/x[:,1].sum(),100*np.median(x[:,0])))
s=collections.defaultdict(float)
for c in C:
    for a,b in res[c]['onefrom']:s[a]+=b*res[c]['one']*res[c]['impo']
print('suppliers of such products',sorted(((a,round(b)) for a,b in s.items()),key=lambda r:-r[1])[:6])
for c in('UKR','RUS','ISR','SDN','YEM','MMR','IRN','TWN','KOR','CHN','USA'):
    if c in res:print('cut off',c,'others lose %.1f billion a year:'%res[c].get('cut',0),[(a,round(b,1)) for a,b in res[c].get('cutby',[])])
json.dump(res,open('results/trade.json','w'),indent=0)
