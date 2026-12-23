"""Fine real-fluid evaporation menu and continuous primary controls: numerical feasible search, not interval EOS roots."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import minimize
import study as s
D=Path(__file__).resolve().parent.parent/'data'
def main():
    menu=[s.cycle(float(273.15+t),32) for t in np.arange(36,68.0001,.25)];menu=[c for c in menu if c is not None];print('menu',len(menu),flush=True)
    def f(v,ret=False):
        m,x=v;x+=273.15;q,r,dp,ph,pw,*_=s.response(2000,float(m),'combined');A=q.sum(axis=(1,2))*250;H=A*(348.15-x)+ph;C=m*s.CP;hot=x+H/C;idle=-s.FAN*H-pw-s.FIX;P=[]
        for c in menu:
            g=s.ETA_G*c['wt']-c['wp']/s.ETA_M+s.FAN*(c['qin']-c['qout']);mo=np.maximum(0,np.minimum(H/c['qin'],np.min((C*(hot[:,None]-s.DTMIN-c['bt']))/c['denom'],axis=1)));P.append(idle+g*mo)
        p=np.asarray(P);j=np.argmax(p,axis=0);v=float(np.maximum(idle,p.max(axis=0)).mean());return (v, float(np.mean(H-ph)), min(menu[k]['te'] for k in j)-273.15,max(menu[k]['te'] for k in j)-273.15) if ret else -v
    z=minimize(f,[14.4632,58.0856],method='Nelder-Mead',bounds=[(4,36),(30,70)],options={'maxiter':80,'xatol':.002,'fatol':.001});p,h,t1,t2=f(z.x,True);row=dict(flow_kg_s=z.x[0],return_C=z.x[1],net_W=p,heat_W=h,evap_min_C=t1,evap_max_C=t2,menu_count=len(menu),converged=z.success,evaluations=z.nfev)
    with open(D/'r3_evap.csv','w',newline='') as fp:w=csv.DictWriter(fp,fieldnames=list(row));w.writeheader();w.writerow(row)
    print(row,flush=True)
if __name__=='__main__':main()
