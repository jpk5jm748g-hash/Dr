"""Common return/flow robust design for two explicit geology scenarios and same finite ORC menu."""
import numpy as np,json
import r10_plant as p
from r11_optimize import model,candidates,evaluate
D=p.DATA

def main():
    cc=p.cycles(30);g1=np.load(D/'wall_64_240.npz')['G'];g2=np.load(D/'wall_48_240_layered.npz')['G'];rows=[];result=[]
    for m in [10.,12.,14.,16.,18.]:
        H1,T1,pw,l1,u1=model(g1,m);H2,T2,pw,l2,u2=model(g2,m);l=max(l1,l2);u=min(u1,u2);x1,c1=candidates(H1,T1,m,l,u,cc);x2,c2=candidates(H2,T2,m,l,u,cc);xx=np.union1d(x1,x2);a,_=evaluate(H1,T1,pw,m,xx,c1);b,_=evaluate(H2,T2,pw,m,xx,c2);j=np.argmax(np.minimum(a,b));ub=min(a.max(),b.max());lb=min(a[j],b[j]);row=dict(m_kg_s=m,return_min_C=55+l,best_common_return_C=55+xx[j],homogeneous_W=a[j],layered_W=b[j],robust_lower_W=lb,robust_upper_W=ub,gap_W=ub-lb,candidates=len(xx));rows.append(row);print(row,flush=True)
        result.extend(dict(m_kg_s=m,return_C=55+x,homogeneous_W=y,layered_W=z) for x,y,z in zip(xx,a,b))
    p.writecsv('r11_robust.csv',rows);p.writecsv('r11_robust_breakpoints.csv',result)
if __name__=='__main__':main()
