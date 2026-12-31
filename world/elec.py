"""Use by kind of contract, branch office and hour (KEPCO, meters read from afar, 2019-05 to 2023; public folder of ClimaEnergy-Lab).
When are the lines to the homes busiest, and how much do homes use in the dear hours?"""
import sys,csv,json,datetime as D,warnings; warnings.filterwarnings("ignore")
import numpy as np, gdown
from collections import defaultdict
from python_calamine import CalamineWorkbook
y=sys.argv[1]
fs=gdown.download_folder("https://drive.google.com/drive/folders/1GrQ7qmvh4-pNLBFUoDQwljGwB78i7OSd",skip_download=True,quiet=True)
f=next(x for x in fs if y in x.path); p=gdown.download(id=f.id,output=f"/tmp/e/{y}.xlsx",quiet=True)
R=CalamineWorkbook.from_path(p).get_sheet_by_name("Sheet1").to_python(); R=R[1:]
hol=set(json.load(open("world/data/kpx_months_holidays.json"))["holidays"])
A=defaultdict(dict); bad=0; dup=0
for r in R:
    try: v=np.array([float(x or 0) for x in r[7:31]]); n=float(r[6]); d=D.date(int(r[2]),int(r[3]),int(r[4]))
    except Exception: bad+=1; continue
    if n<=0: bad+=1; continue
    k=(str(r[0]),str(r[1]),str(r[5]).strip()); 
    if d in A[k]: dup+=1
    A[k][d]=(n,v)
print(y,len(R),"rows, unreadable",bad,"double",dup)
kinds=sorted({k[2] for k in A}); br=sorted({k[:2] for k in A}); days=sorted({d for a in A.values() for d in a}); print("kinds",kinds,"branches",len(br),"days",len(days),days[0],days[-1])
w=np.array([d.weekday() for d in days]); m=np.array([d.month for d in days]); dear=np.zeros((len(days),24),bool); dear[:,9:21]=(w<5)[:,None]
sea={"summer":(6,7,8),"winter":(11,12,1,2),"other":(3,4,5,9,10)}
ix={d:i for i,d in enumerate(days)}
def arr(k):
    N=np.full(len(days),np.nan); V=np.full((len(days),24),np.nan)
    for d,(n,v) in A.get(k,{}).items(): N[ix[d]]=n; V[ix[d]]=v
    with np.errstate(all="ignore"): U=V/N[:,None]
    t=np.nansum(U,1); md=np.nanmedian(np.where(np.isnan(N),np.nan,t)) if (~np.isnan(N)).any() else np.nan
    x=(t>4*md)|(t<md/4)|(V<0).any(1)|((V==0).sum(1)>6)&(md>0); U[x&~np.isnan(N)]=np.nan
    return N,V,U,int((x&~np.isnan(N)).sum())
# whole country
w_=csv.writer(open(f"world/data/use_by_kind_{y}.csv","w")); w_.writerow(["day","kind","meters"]+[f"kwh_per_meter_{h}" for h in range(24)]); dropped=0
G={}
for c in kinds:
    S=np.zeros((len(days),24)); M=np.zeros(len(days))
    for b in br:
        N,V,U,q=arr((*b,c)); dropped+=q; ok=~np.isnan(U).any(1); S[ok]+=V[ok]; M[ok]+=N[ok]
    G[c]=(S,M)
    for i,d in enumerate(days):
        if M[i]>0: w_.writerow([d.strftime("%Y%m%d"),c,int(M[i])]+[f"{x:.4f}" for x in S[i]/M[i]])
print("branch-days dropped as faulty",dropped)
for c in kinds:
    S,M=G[c]; o=M>0
    if not o.any(): continue
    U=S[o]/M[o][:,None]; sh={n:round(float(S[np.isin(m,ms)][dear[np.isin(m,ms)]].sum()/max(S[np.isin(m,ms)].sum(),1e-9)),4) for n,ms in sea.items()}
    print(f"{c}: meters {int(np.median(M[o])):,} ({int(M[o][0]):,} to {int(M[o][-1]):,}), kWh per meter and day {U.sum(1).mean():.2f}, share of use in the dear hours {sh}, all {S[dear].sum()/S.sum():.4f}; mean by hour {np.round(U.mean(0),3).tolist()}")
H=next(c for c in kinds if "주택" in c); out={}
def cells(U,N):
    o=~np.isnan(U).any(1); X=np.where(o[:,None],U,-1).ravel(); t=np.argsort(-X)[:N]; q=np.zeros(X.size); q[t]=1/N; q=q.reshape(U.shape); return q
for name in ("homes","all"):
  for N in (50,100,200,400):
    T=[]; WT=[]; HR=np.zeros(24); LF=[]
    for b in br:
        Nh,Vh,Uh,_=arr((*b,H))
        if (~np.isnan(Uh).any(1)).sum()<len(days)*.9: continue
        if name=="homes": U=Uh
        else:
            U=np.zeros_like(Uh); g=~np.isnan(Uh).any(1)
            for c in kinds:
                Nc,Vc,Uc,_=arr((*b,c)); mm=np.nanmean(Nc) if (~np.isnan(Nc)).any() else 0
                if mm==0: continue
                z=np.isnan(Uc).any(1); Uc=np.where(z[:,None],np.nanmean(Uc,0) if (~z).any() else 0,Uc); U+=mm*Uc
            U[~g]=np.nan
        q=cells(U,N); wt=np.nansum(Vh); T.append([q[np.isin(m,ms)][(dear if a else ~dear)[np.isin(m,ms)]].sum() for ms in sea.values() for a in (1,0)]); WT.append(wt); HR+=wt*q.sum(0)
        o=~np.isnan(U).any(1); LF.append(U[o].mean()/np.sort(U[o].ravel())[-N:].mean())
    T=np.array(T); WT=np.array(WT)/sum(WT); mean=WT@T; out[f"{name}{N}"]=mean.tolist(); out[f"{name}{N}_lf"]=float(WT@np.array(LF))
    print(f"{name}, {N} busiest hours in each of {len(T)} branches: summer dear {mean[0]:.3f} other {mean[1]:.3f}, winter {mean[2]:.3f} {mean[3]:.3f}, other months {mean[4]:.3f} {mean[5]:.3f}; branches with more than half in dear hours {np.mean(T[:,[0,2,4]].sum(1)>.5):.2f}; load factor {WT@np.array(LF):.3f}; by hour {np.round(HR/HR.sum(),3).tolist()}")
json.dump(out,open(f"world/results/elec_{y}.json","w"))
