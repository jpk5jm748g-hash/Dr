"""Theorem 79.40 with measured use of homes by hour, what was paid for readiness in each year, the lines to the homes, and other loads for 2026."""
import re,json,csv
src=open("hours6.py").read().split("# cost of the highest load")[0]; exec(src)
print("\n===== hours8 =====")
CP=json.load(open("data/capacity_payments.json")); YR=list(range(2020,2027))
# ---- use of homes by hour
HU={}
for y in range(2019,2024):
    for r in csv.reader(open(f"data/use_by_kind_{y}.csv")):
        if r[1]=="주택용": HU[r[0]]=[float(v) for v in r[3:]]
ix={k:i for i,k in enumerate(k1)}; act=np.full(P.shape,np.nan)
for k,v in HU.items():
    if k in ix: act[ix[k]]=v
full=np.isin(Y,(2020,2021,2022))
lv={y:np.nanmean(act[Y==y]) for y in (2020,2021,2022)}
rel=np.full(P.shape,np.nan)
for y in lv: rel[Y==y]=act[Y==y]/lv[y]
prof=np.zeros(P.shape)
for mth in range(1,13):
    for z in (0,1):
        q=(Mo==mth)&((wd>=5)==z); prof[q]=np.nanmean(rel[q&full],0)
UA=np.where(np.isnan(rel),prof,rel)
S={n:float(UA[full&np.isin(Mo,ms)][dear[full&np.isin(Mo,ms)]].sum()/UA[full&np.isin(Mo,ms)].sum()) for n,ms in sea.items()}
allS=float(UA[full][dear[full]].sum()/UA[full].sum()); us={n:float(UA[full&np.isin(Mo,ms)].sum()/UA[full].sum()) for n,ms in sea.items()}
print("(1) share of the use of homes in the dear hours, 2020 to 2022:",{n:round(v,4) for n,v in S.items()},"all",round(allS,4),"; share of the year's use:",{n:round(v,3) for n,v in us.items()})
print("    by year:",{y:round(float(UA[Y==y][dear[Y==y]].sum()/UA[Y==y].sum()),4) for y in lv})
def dw(A,k,U=UA): D_=dear[k]; a=A[k]; u=U[k]; return (a[D_]*u[D_]).sum()/u[D_].sum()-(a[~D_]*u[~D_]).sum()/u[~D_].sum()
def val2(n,d,mo,e=.2):
    s=S[n]; J=np.outer(PG,[s,1-s]); a,b=post[n]; cb=s*a+(1-s)*b; tr=(cb+(1-s)*d,cb-s*d)
    def tt(po): return sum(J[g,k]*(g1(MG[g],po[k],e)+(po[k]-tr[k])*((MG[g]/po[k])**e-1)) for g in range(3) for k in range(2))
    f=tt((cb,cb)); return mo*Q*(tt((a,b))-f)/1e6, mo*Q*(tt(tr)-f)/1e6
def year(A,sel,e=.2,ex=None): 
    r={}; v=b=0
    for n,ms in sea.items(): d=dw(A,sel&np.isin(Mo,ms))+(ex or {}).get(n,0); x=val2(n,d,len(ms),e); r[n]=d; v+=x[0]; b+=x[1]
    return r,v,b
need={n:(post[n][0]-post[n][1])/2 for n in sea}
fm=lambda r: ", ".join(f"{n} {d:.1f}{'' if d>need[n] else ' (fails)'}" for n,d in r.items())
# ---- capacity payments of each year
pk={y:W[Y==y].max() for y in YR}; ld=lambda q: W[q].sum()
V={2020:515107,2021:535985,2022:550832}; V[2023]=364545.123*ld(Y==2023)/ld((Y==2023)&(Mo<=8))
print(f"(2) traded in 2023, from January to August and the load: {V[2023]:,.0f} GWh")
pay={y:CP["cp_won_per_kwh"][str(y)]*V[y]*1e6 for y in V}; pay[2024]=8.2274e12
rc=sum(CP["rcp_end"]["2025"])/sum(CP["rcp_end"]["2024"]); pay[2025]=pay[2026]=8.2274e12*rc
print("    paid for readiness, trillion won:",{y:round(float(v)/1e12,3) for y,v in pay.items()},f"(2025, 2026: 2024 times {rc:.4f}, list prices of the ends of the years)")
print(f"    check for January to August 2024: {14.83*368868.041/1e6:.3f} trillion won; 2023 from months: {(13.52*364545.123)/1e6:.3f} to August")
K={y:pay[y]/(pk[y]*1000) for y in YR}; print("    won for each kW of the highest load:",{y:round(v) for y,v in K.items()})
def capy(N,KK,L=W):
    C=np.zeros(P.shape)
    for y in KK:
        i=np.where(Y==y)[0]; w_=L[i].ravel().copy(); w_[np.isnan(w_)]=-1; o=np.argsort(-w_)[:N]; c=np.zeros(w_.size); c[o]=KK[y]/N; C[i]=c.reshape(-1,24)
    return C
A0=np.ones(Y.size,bool); T={}; C=capy(100,K); out={"month":[],"rows":[]}
print("(3) d weighted with the use of homes, energy alone | with what was paid in each year; tariff against one price per season, billion won a year | best two prices")
for y in YR+["all"]:
    q=A0 if y=="all" else Y==y; r0,v0,b0=year(P,q); r1,v1,b1=year(P+C,q); T[y]=(r0,v0,r1,v1,b1); print(f"  {y}: {fm(r0)}; {v0:+.1f} | {fm(r1)}; {v1:+.1f} | {b1:.1f}")
    out["rows"].append([str(y),v0,v1,0,b0,b1]+[x for n in sea for x in (r0[n],r1[n])])
print("    passes with capacity: "+", ".join(f"{n} {sum(T[y][2][n]>need[n] for y in YR)} of 7" for n in sea)+"; energy alone: "+", ".join(f"{n} {sum(T[y][0][n]>need[n] for y in YR)} of 7" for n in sea))
print("    hours counted equally as before, all years: "+", ".join(f"{n} {dif(P,np.isin(Mo,ms)):.1f} / {dif(P+C,np.isin(Mo,ms)):.1f}" for n,ms in sea.items()))
print("    typical days instead of the days themselves for 2020 to 2022: "+fm(year(P+C,A0)[0])+" -> "+", ".join(f"{n} {dw(P+C,np.isin(Mo,ms),prof):.1f}" for n,ms in sea.items()))
for N in (50,200,400): r,v,b=year(P+capy(N,K),A0); print(f"    {N} hours: {fm(r)}; {v:+.1f}")
print("    responses 0.1, 0.3:",[round(float(year(P+C,A0,e)[1]),1) for e in (.1,.3)])
for nm,k in (("least of all years",min(K.values())),("greatest of all years",max(K.values()))): r=[year(P+capy(100,{y:k for y in YR}),Y==y)[1] for y in YR]; print(f"    the same {k:,.0f} won in all years ({nm}): "+", ".join(f"{y} {v:+.1f}" for y,v in zip(YR,r))+f"; all {year(P+capy(100,{y:k for y in YR}),A0)[1]:+.1f}")
def brk(q):
    lo,hi=0,3
    for _ in range(40):
        c=(lo+hi)/2; 
        if year(P+c*C,q)[1]>0: hi=c
        else: lo=c
    return hi
print("    the tariff breaks even at this part of what was paid: all "+f"{brk(A0):.2f}, "+", ".join(f"{y} {brk(Y==y):.2f}" for y in YR))
# as it was really paid by month
m12={9:12.97,10:9.56,11:14.47,12:18.87,1:20.53,2:17.71,3:11.45,4:8.30,5:8.44,6:12.44,7:19.50,8:17.25}
sh={a:v*W[((Y==2023)&(Mo==a)) if a>=9 else ((Y==2024)&(Mo==a))].sum() for a,v in m12.items()}; t_=sum(sh.values()); sh={a:v/t_ for a,v in sh.items()}
print("(4) paid by month, September 2023 to August 2024, share of the year:",{a:round(float(v),3) for a,v in sorted(sh.items())},"summer",round(sum(sh[a] for a in (6,7,8)),3),"winter",round(sum(sh[a] for a in (11,12,1,2)),3))
def capm(N):
    C_=np.zeros(P.shape)
    for y in YR:
        for a in range(1,13):
            i=np.where((Y==y)&(Mo==a))[0]; w_=W[i].ravel(); o=np.argsort(-w_)[:N]; c=np.zeros(w_.size); c[o]=K[y]*sh[a]/N; C_[i]=c.reshape(-1,24)
    return C_
for N in (8,20,50): r=[year(P+capm(N),Y==y)[1] for y in YR]; z=year(P+capm(N),A0); print(f"    each month's payment on its {N} highest hours: {fm(z[0])}; all {z[1]:+.1f}; "+", ".join(f"{y} {v:+.1f}" for y,v in zip(YR,r)))
# ---- lines to the homes
Rk=1066*3/226; Re=11.33; print(f"(5) use of the lines at low voltage: {Rk:.2f} won per kWh for the 3 kW of a home with 226 kWh a month and {Re} won for each kWh, together {Rk+Re:.2f}")
E={y:json.load(open(f"results/elec_{y}.json")) for y in (2020,2021,2022)}
def dist(kind,N,R,ys=(2020,2021,2022)):
    o=np.mean([E[y][f"{kind}{N}"] for y in ys],0); r={}
    for i,n in enumerate(sea): a,b=o[2*i],o[2*i+1]; r[n]=R*(a/(us[n]*S[n])-b/(us[n]*(1-S[n])))
    return r,o
KL={"homes":"lines loaded like the homes of a branch","all":"lines loaded like all users of a branch"}
for kind in KL:
    for N in (50,100,200,400):
        r,o=dist(kind,N,Rk+Re); tau={n:o[2*i]/(o[2*i]+o[2*i+1]) for i,n in enumerate(sea)}; z=year(P+C,A0,ex=r); print(f"  {KL[kind]}, {N} busiest hours: share of them that is dear: "+", ".join(f"{n} {v:.3f} (of all {o[2*i]+o[2*i+1]:.3f})" for i,(n,v) in enumerate(tau.items()))+"; change of d: "+", ".join(f"{n} {v:+.1f}" for n,v in r.items())+f"; all costs: {fm(z[0])}; {z[1]:+.1f} billion, best two prices {z[2]:.1f}")
for y in (2020,2021,2022): r=[dist("homes",N,Rk+Re,(y,))[0] for N in (50,100,200,400)]; print(f"    homes, {y} alone, change of d with 50, 100, 200, 400 hours: "+"; ".join(f"{n} "+", ".join(f"{x[n]:+.1f}" for x in r) for n in sea))
r,_=dist("homes",100,Rk); z=year(P+C,A0,ex=r); print("    only the part for the kW: "+", ".join(f"{n} {v:+.1f}" for n,v in r.items())+f"; {z[1]:+.1f}")
print("    every year, lines like homes, 100 hours: "+", ".join(f"{y} {year(P+C,Y==y,ex=dist('homes',100,Rk+Re)[0])[1]:+.1f}" for y in YR))
hU=UA[full&(wd<5)&np.isin(Mo,(6,7,8))].mean(0); print("    use of homes by hour, weekdays in summer, mean 1:",np.round(hU/hU.mean(),2).tolist())
out["home"]={n:[(UA[full&(wd<5)&np.isin(Mo,ms)].mean(0)).tolist(),(UA[full&(wd>=5)&np.isin(Mo,ms)].mean(0)).tolist()] for n,ms in sea.items()}
print("    each month's payment on its 20 highest hours, and the lines: "+(lambda z:f"{fm(z[0])}; all {z[1]:+.1f}; ")(year(P+capm(20),A0,ex=dist("homes",100,Rk+Re)[0]))+", ".join(f"{y} {year(P+capm(20),Y==y,ex=dist('homes',100,Rk+Re)[0])[1]:+.1f}" for y in YR))
print("    how much of the 25.48 won may fall on the lines at worst: least tau of the dear hours in summer over years and numbers of hours",min(E[y][f"homes{N}"][0]/(E[y][f"homes{N}"][0]+E[y][f"homes{N}"][1]) for y in E for N in (50,100,200,400)),"against the share of use",round(S["summer"],4))
hr={}
for kind in ("homes","all"):
    a=[]
    for y in (2020,2021,2022):
        l=next(x for x in open(f"results/elec_{y}.txt") if x.startswith(f"{kind}, 100 ")); a.append(json.loads(l[l.rindex("["):]))
    hr[kind]=np.mean(a,0).tolist()
out["hr"]=hr; print("    100 busiest hours by hour of the day, mean of 2020 to 2022: homes, 18 to 23 h",round(sum(hr["homes"][18:23]),3),"; all users, 9 to 18 h",round(sum(hr["all"][9:18]),3))
# ---- load of 2026
F_=np.full(P.shape,np.nan); M_=np.zeros(P.shape,bool)
for r in list(csv.reader(open("data/load_2026_sources.csv")))[1:]:
    if r[0] not in ix: continue
    if r[1]=="source": M_[ix[r[0]]]=[x=="A" for x in r[2:]]
    else: F_[ix[r[0]]]=[float(x) for x in r[2:]]
i6=Y==2026; ov=~np.isnan(F_)&M_; print(f"(6) 2026: {M_[i6].sum():,} hours measured, {(~M_[i6]).sum():,} filled in; forecast of the exchange in {(~np.isnan(F_[i6])).sum():,}; where both are there, forecast (mainland) over measured: mean {np.mean(F_[ov]/W[ov]):.4f}, spread {np.std(F_[ov]/W[ov]):.4f}, correlation {np.corrcoef(F_[ov],W[ov])[0,1]:.4f}")
q=np.mean(F_[ov]/W[ov]); LL={"as before":W,"measured hours alone":np.where(i6[:,None]&~M_,np.nan,W),"forecast of the exchange where nothing is measured":np.where(i6[:,None]&~M_&~np.isnan(F_),F_/q,W),"forecast of the exchange wherever there is one":np.where(i6[:,None]&~np.isnan(F_),F_/q,W)}
b=set(np.argsort(-W[i6].ravel())[:100])
for nm,L in LL.items():
    x=L[i6].ravel().copy(); x[np.isnan(x)]=-1; o=set(np.argsort(-x)[:100]); c=capy(100,K,L); z=year(P+c,i6); a=year(P+c,A0); mf=sum((~M_[i6]).ravel()[list(o)]); print(f"    {nm}: {len(o&b)} of the 100 highest hours the same, {mf} of them filled in; 2026: {fm(z[0])}; {z[1]:+.1f}; all years {a[1]:+.1f}")
n6=~i6; z=year(P+C,n6); print(f"    without 2026: {fm(z[0])}; {z[1]:+.1f}")
# ---- all costs together
r5,_=dist("homes",100,Rk+Re); Ct=capy(100,{y:K[y]+Kt if False else K[y]+2*12*667.61 for y in YR}); z=year(P+Ct,A0,ex=r5); print(f"(7) fuel, readiness, both grids: {fm(z[0])}; {z[1]:+.1f} billion, best two prices {z[2]:.1f}; every year "+", ".join(f"{y} {year(P+Ct,Y==y,ex=r5)[1]:+.1f}" for y in YR))
def best(A,q,ex=None): 
    r=year(A,q,ex=ex)[0]; return "; ".join(f"{n} {S[n]*post[n][0]+(1-S[n])*post[n][1]+(1-S[n])*d:.0f} and {S[n]*post[n][0]+(1-S[n])*post[n][1]-S[n]*d:.0f}" for n,d in r.items())
l3=Y>=2024; print("    best two prices 2024 to 2026, fuel and readiness: "+best(P+C,l3)+" | with the lines: "+best(P+C,l3,r5)); print("    d of 2024 to 2026: "+fm(year(P+C,l3)[0]))
for y in YR:
    for a in range(1,13): k=(Y==y)&(Mo==a); n=next(u for u,v in sea.items() if a in v); out["month"].append([y,a,dw(P,k),2*need[n]])
ok={n:[int(sum(d>need[n] for y,a,d,e in out["month"] if a in sea[n])),7*len(sea[n])] for n in sea}; print("    months that pass, energy alone:",ok)
for n,ms in sea.items():
    k=l3&np.isin(Mo,ms); A=(P+C)[k]; U=UA[k]; w5=wd[k]<5; r=[]
    for a in range(24):
        q=np.zeros(A.shape,bool); q[np.ix_(w5,[(a+j)%24 for j in range(12)])]=True; s_=U[q].sum()/U.sum(); d=(A*U)[q].sum()/U[q].sum()-(A*U)[~q].sum()/U[~q].sum(); r.append((s_*(1-s_)*d*d,d))
    j=int(np.argmax([x[0] for x in r])); print(f"    {n}: the twelve hours that bring most begin at {j}: {r[j][0]:.0f} against {r[9][0]:.0f} from nine (s(1-s)d^2)")
# numbers of the older paragraphs with the measured share
print("(8) tariff as cost, share measured: "+"; ".join(f"response {e}: {sum(val2(n,post[n][0]-post[n][1],len(ms),e)[0] for n,ms in sea.items()):.1f}" for e in (.1,.2,.3)))
print("    old difference 26.6 won: "+", ".join(f"{n} {val2(n,26.6,len(ms))[0]:+.1f} (best {val2(n,26.6,len(ms))[1]:.1f})" for n,ms in sea.items()))
def joint(order,s):
    J=np.zeros((3,2)); left=s
    for g in order: t=min(left,PG[g]); J[g,0]=t; left-=t
    J[:,1]=PG-J[:,0]; return J
for e in (.1,.2,.3): print(f"    gain of the tariff over the old one, response {e}: least, same shape, greatest: "+", ".join(f"{sum(len(ms)*Q*sum(J_f(S[n])[g,k]*g1(MG[g],post[n][k],e) for g in range(3) for k in range(2)) for n,ms in sea.items())/1e6:.0f}" for J_f in (lambda s:joint([2,1,0],s),lambda s:np.outer(PG,[s,1-s]),lambda s:joint([0,1,2],s))))
def adv(Jf,e):
    t=0
    for n,ms in sea.items():
        J=Jf(S[n]); a,b=post[n]; cb=S[n]*a+(1-S[n])*b; t+=len(ms)*Q*(sum(J[g,k]*g1(MG[g],(a,b)[k],e) for g in range(3) for k in range(2))-sum(J[g,k]*(g1(MG[g],cb,e)+(cb-(a,b)[k])*((MG[g]/cb)**e-1)) for g in range(3) for k in range(2)))/1e6
    return t
for e in (.1,.2,.3): print(f"    hours against one price, response {e}: "+", ".join(f"{adv(j,e):.1f}" for j in (lambda s:joint([2,1,0],s),lambda s:np.outer(PG,[s,1-s]),lambda s:joint([0,1,2],s))))
rr=dist("homes",100,Rk+Re)[0]; aa=dist("all",100,Rk+Re)[0]; out["lines"]={"homes":rr,"all":aa,"total":z[0],"tot":T["all"][2],"en":T["all"][0]}; lin=[float(year(P+C,A0 if y=="all" else Y==y,ex=rr)[1]) for y in YR+["all"]]
for r,v in zip(out["rows"],lin): r[3]=v
out["K"]={str(y):K[y] for y in YR}; out["pay"]={str(y):pay[y] for y in YR}; out["S"]=S; out["us"]=us
json.dump(out,open("results/hours8.json","w"))
