"""Finite-menu continuous-return ratio optimum; endpoint proof via concave positive stream exergy."""
import numpy as np,json
import r10_plant as p
from r11_optimize import model,candidates,evaluate
D=p.DATA

def main():
    cc=p.cycles(30);rows=[]
    for name in ['wall_64_240','wall_48_240_layered']:
      g=np.load(D/(name+'.npz'))['G']
      for m in [10.,12.,14.,16.,18.]:
        H,T,pw,l,u=model(g,m);xx,lines=candidates(H,T,m,l,u,cc);val,heat=evaluate(H,T,pw,m,xx,lines);assert np.all((T[:,0]>=0)&(T[:,0]<=1))
        hot=T[:,0,None]*xx+T[:,1,None];ret=328.15+xx;assert np.all(hot>ret)
        ex=np.mean(m*p.CP*((hot-ret)-293.15*np.log(hot/ret)),axis=0);assert (ex>0).all()
        rat=val/ex;eff=val/heat;j=int(np.argmax(rat));k=int(np.argmax(eff));rows.append(dict(model=name,m_kg_s=m,exergy_best_return_C=55+xx[j],max_exergy_eff=rat[j],net_at_exergy_optimum_W=val[j],heat_at_exergy_optimum_W=heat[j],stream_exergy_W=ex[j],thermal_best_return_C=55+xx[k],max_thermal_eff=eff[k],net_at_thermal_optimum_W=val[k],min_hot_slope=T[:,0].min(),max_hot_slope=T[:,0].max()))
    p.writecsv('r11_exergy.csv',rows)
    for n in ['wall_64_240','wall_48_240_layered']:
      print(max((r for r in rows if r['model']==n),key=lambda r:r['max_exergy_eff']))
if __name__=='__main__':main()
