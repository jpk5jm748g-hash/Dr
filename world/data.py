"""World calculations: OECD inter-country table 2024, World Bank poverty and development data."""
import numpy as np,json,urllib.request,zipfile,io,csv,re,sys,time
def get(u,t=5):
    for k in range(t):
        try:return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=240).read()
        except Exception as e:print('retry',u[:110],e,flush=True);time.sleep(5*(k+1))
out={}
z=zipfile.ZipFile(io.BytesIO(get('https://webfs-sti.oecd.org/files/STI-PIE/ICIO/2026/2020-2024_SML.zip')));print(z.namelist())
f=[n for n in z.namelist() if '2024' in n and n.lower().endswith('.csv')][0]
rd=csv.reader(io.TextIOWrapper(z.open(f)));H=next(rd)[1:];R=[];D=[]
for r in rd:R.append(r[0]);D.append(np.array([float(x or 0) for x in r[1:]]))
D=np.array(D);print(D.shape,R[-5:],H[-8:])
sec=[k for k,r in enumerate(R) if re.match(r'^[A-Z0-9]{3}_',r) and r in set(H)];N=len(sec);names=[R[k] for k in sec];cty=[n[:3] for n in names];C=list(dict.fromkeys(cty));n=len(C);ci=np.array([C.index(c) for c in cty])
hc={h:k for k,h in enumerate(H)};Z=D[np.ix_(sec,[hc[x] for x in names])]
fd=[(k,h) for h,k in hc.items() if h not in set(names) and h[:3] in C and not h.upper().startswith('OUT')];F=np.zeros((N,n))
for k,h in fd:F[:,C.index(h[:3])]+=D[sec,k]
X=Z.sum(1)+F.sum(1);oc=[k for h,k in hc.items() if h.upper() in('OUT','OUTPUT','TOTAL')]
if oc:print('largest gap rows',np.abs(X-D[sec,oc[0]]).max())
VA=X-Z.sum(0);print('countries',n,'industries',N/n,'final demand columns',len(fd),'world value added incl taxes, billion',VA.sum()/1e3)
pos=X>1e-9;A=np.where(pos,Z/np.where(pos,X,1),0);v=np.where(pos,VA/np.where(pos,X,1),0)
I=np.eye(N);LF=np.linalg.solve(I-A,F);tot=v@LF;LLF=np.linalg.solve(I-A,LF);Rr=(v@LLF)/tot
E=np.zeros((n,n))
for j in range(n):np.add.at(E[:,j],ci,v*LF[:,j]) # value added of i in final demand of j
S=np.zeros((N,n))
for j in range(n):S[:,j]=Z[:,ci==j].sum(1)+F[:,j]
Mx=np.zeros((n,n));np.add.at(Mx,ci,S);Y=Mx.sum(1);Xd=Mx.sum(0);va=np.bincount(ci,VA,n);beta=va/Y;pi=Mx/Xd;eps=5.
aut=1-np.diag(pi)**(1/(eps*beta));Inc=Xd-(1-beta)*Y;Def=Inc-va
def solve(t): # t[i,j] tariff of j on goods of i; exact changes, one good per country, trade elasticity eps, input-output links
    w=np.ones(n);Xn=Xd.copy();P=np.ones(n);lab=va.copy()
    for it in range(20000):
        for _ in range(3):c=w**beta*P**(1-beta);P=((pi*((c[:,None]*(1+t))**-eps)).sum(0))**(-1/eps)
        pn=pi*((c[:,None]*(1+t)/P)**-eps);rev=(t/(1+t)*pn).sum(0)
        Yn=lab*w/beta;inc=w*lab+Def*(w@lab)/lab.sum();Xn=((1-beta)*Yn+inc)/(1-rev)
        sales=(pn/(1+t)*Xn).sum(1);g=sales/Yn;w=w*g**.3;w/=(w@lab)/lab.sum()
        if np.abs(g-1).max()<1e-10:break
    return (inc+rev*Xn)/P/Inc-1,it
z0,_=solve(np.zeros((n,n)));print('no change check',np.abs(z0).max())
tau=.10;rows=[];d=.95
for i in range(n):
    t=np.zeros((n,n));t[:,i]=tau;t[i,i]=0;a,_=solve(t);t[i,:]=tau;t[i,i]=0;b,_=solve(t)
    G,Los=a[i],(np.delete(a*Inc,i)).sum();Wr=-b[i];T=0
    if G>0:
        if Wr<=0 or G>Wr*d/(1-d):T=-1
        else:T=int(np.ceil(np.log(1-G*(1-d)/(d*Wr))/np.log(d)))
    rows.append((G,Los,b[i],T))
t=np.full((n,n),tau);np.fill_diagonal(t,0);al,_=solve(t)
for i,c in enumerate(C):
    o=np.argsort(-np.where(np.arange(n)==i,-1,E[i]))[:3];lo=E[:,i].copy();lo[i]=0;q=np.argsort(-lo)[:3]
    out[c]=dict(gdp=va[i]/1e3,own=pi[i,i],autarky=aut[i],rounds=Rr[i],foreign=1-E[i,i]/va[i],cust=[(C[k],E[i,k]/va[i]) for k in o],G=rows[i][0]*Inc[i]/1e3,Gp=rows[i][0],others=rows[i][1]/1e3,war=rows[i][2],T=rows[i][3],allwar=al[i],hurt=.3*lo.sum()/1e3,hurtby=[(C[k],lo[k]/lo.sum()) for k in q])
g=np.array([r[0]*Inc[i] for i,r in enumerate(rows)]);l=np.array([r[1] for r in rows])
print('tariff of 10 percent by one country: own gain positive in %d of %d; world loses in %d of %d; median ratio of others loss to own gain %.2f'%((g>0).sum(),n,(g+l<0).sum(),n,np.median((-l/g)[g>0])))
print('all tariffs of 10 percent: world loses %.3f percent, %.0f billion; countries that gain %d'%(-100*(al*Inc).sum()/Inc.sum(),-(al*Inc).sum()/1e3,(al>0).sum()))
print('truce lengths',np.bincount([r[3] for r in rows if r[3]>=0]),'never enough',[C[i] for i,r in enumerate(rows) if r[3]<0])
print('R world %.3f min %.3f max %.3f; autarky cost median %.3f'%((Rr*tot).sum()/tot.sum(),Rr.min(),Rr.max(),np.median(aut)))
json.dump(out,open('results/icio.json','w'),indent=0)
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
j=json.loads(get('https://api.worldbank.org/v2/country/all/indicator/PA.NUS.PPPC.RF?format=json&per_page=20000&date=2021'))
for r in j[1]:
    if r['countryiso3code'] in W and r['value']:W[r['countryiso3code']]['plr']=r['value']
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
