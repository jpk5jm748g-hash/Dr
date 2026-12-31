"""Use by kind of contract and hour, 2019 to 2023, from the public folder of ClimaEnergy-Lab: what is in the files?"""
import sys,glob,os,time
import gdown
from python_calamine import CalamineWorkbook
y=sys.argv[1]; t=time.time()
fs=gdown.download_folder("https://drive.google.com/drive/folders/1GrQ7qmvh4-pNLBFUoDQwljGwB78i7OSd",skip_download=True,quiet=True)
f=next(x for x in fs if y in x.path); print(f.id,f.path); p=gdown.download(id=f.id,output=f"/tmp/e/{y}.xlsx",quiet=True); print(p,os.path.getsize(p),round(time.time()-t))
w=CalamineWorkbook.from_path(p); print(w.sheet_names)
for s in w.sheet_names[:14]:
    r=w.get_sheet_by_name(s).to_python(nrows=6) if True else None; print(s,w.get_sheet_by_name(s).height,w.get_sheet_by_name(s).width); [print("  ",x[:40]) for x in r]
print(round(time.time()-t))
