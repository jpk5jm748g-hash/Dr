"""Cross-check: use of homes in each branch office by season and class of hours, with the cost of each hour, 2020 to 2022."""
import sys,json,io,contextlib
YY=int(sys.argv[1]); import numpy as np
buf=io.StringIO()
import os; os.chdir("world")
with contextlib.redirect_stdout(buf): exec(open("hours8.py").read())
y=YY; c0=P[Y==y]; c1=(P+C)[Y==y]; dd=dear[Y==y]; mm=Mo[Y==y]; kd=[k for k,v in zip(k1,Y) if v==y]
import gdown; from python_calamine import CalamineWorkbook
fs=gdown.download_folder("https://drive.google.com/drive/folders/1GrQ7qmvh4-pNLBFUoDQwljGwB78i7OSd",skip_download=True,quiet=True)
f=next(x for x in fs if str(y) in x.path); p=gdown.download(id=f.id,output=f"/tmp/{y}.xlsx",quiet=True)
A={}; ii={k:i for i,k in enumerate(kd)}
for r in CalamineWorkbook.from_path(p).get_sheet_by_name("Sheet1").to_python()[1:]:
    if "주택" not in str(r[5]): continue
    try: k=f"{int(r[2])}{int(r[3]):02d}{int(r[4]):02d}"; n=float(r[6]); v=[float(x or 0) for x in r[7:31]]
    except Exception: continue
    if k in ii and n>0:
        a=A.setdefault((str(r[0]),str(r[1])),(np.full((len(kd),24),np.nan),np.full(len(kd),np.nan))); a[0][ii[k]]=v; a[1][ii[k]]=n
out=[]
for b,(U,N) in A.items():
    u=U/N[:,None]; t=np.nansum(u,1); md=np.nanmedian(np.where(np.isnan(N),np.nan,t)); bad=np.isnan(N)|(t>4*md)|(t<md/4)|(U<0).any(1)|((U==0).sum(1)>6); u[bad]=np.nan
    if (~bad).mean()<.9: continue
    g=~bad; r={"b":"/".join(b),"m0":float(np.nanmedian(N[:30])),"m1":float(np.nanmedian(N[-30:])),"use":float(np.nansum(U[g]))}
    for n,ms in sea.items():
        q=np.isin(mm,ms)&g; r[n]=[float(z) for z in ((u[q]*dd[q]).sum(),(u[q]*~dd[q]).sum(),(u[q]*dd[q]*c0[q]).sum(),(u[q]*~dd[q]*c0[q]).sum(),(u[q]*dd[q]*c1[q]).sum(),(u[q]*~dd[q]*c1[q]).sum())]
    out.append(r)
json.dump(out,open(f"results/branch_{y}.json","w")); print(y,len(out),"branch offices")
