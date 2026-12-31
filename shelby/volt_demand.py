"""With the current of every line (A) and a scale of all demands. Service of the Shelby test bed with voltage, transformer and pressure limits.
upper: second-order cone relaxation of the full AC equations; lower: a feasible AC and hydraulic operating point with integer taps."""
import sys,json,itertools,time,numpy as np,networkx as nx,cvxpy as cp,casadi as ca
from model import N,COMP,CI,NC,PT,WT,pm,value
VL,VU,HMIN=.95,1.05,14.
S=sys.path[0]+'/data';o=json.load(open(S+'/power/power.json'))['_object']
def T(k):
    q=json.loads(o[k]['_object']);return {r[q['columns'].index('name')]:dict(zip(q['columns'],r)) for r in q['data']}
LN,TR=T('line'),T('trafo');ZB=23.**2;w0=2*np.pi*o['f_hz'];TPHI=.2;TM=.75
def imp(c):
    if c in LN: l=LN[c];return l['r_ohm_per_km']*l['length_km']/ZB,l['x_ohm_per_km']*l['length_km']/ZB,w0*l['c_nf_per_km']*1e-9*l['length_km']*ZB
    t=TR[c];r=t['vkr_percent']/100/t['sn_mva'];z=t['vk_percent']/100/t['sn_mva'];return r,(z*z-r*r)**.5,0.
PB=[(l[0],l[1],l[2])+imp(l[0]) for l in N['plink']];SN={c:TR[c]['sn_mva'] for c in TR};SRC=N['src'];TAP=[1/(1+.015*k) for k in range(-9,10)]
PIPE=[(l[0],l[1],l[2],10.67*(l[4]*1000)*(1000/86400)**1.852/(100**1.852*.3**4.87)) for l in N['pipe']] # flow in Ml/day
LD={};[LD.setdefault(n,[]).append(p) for n,p in N['load'].values()];MO={};[MO.setdefault(pm[p][0],[]).append(p) for p in N['pump']]
def live(F):
    f={COMP[i] for i in F};G=nx.Graph();G.add_nodes_from(n for _,a,b,*_ in PB for n in(a,b));br=[b for b in PB if b[0] not in f];G.add_edges_from((b[1],b[2]) for b in br)
    s=[c for c in SRC if c not in f];on=set().union(*[nx.node_connected_component(G,SRC[c][0]) for c in s]) if s else set()
    br=[b for b in br if b[1] in on];H=nx.Graph();H.add_nodes_from(n for _,a,b,_ in PIPE for n in(a,b));pi=[p for p in PIPE if p[0] not in f];H.add_edges_from((p[1],p[2]) for p in pi)
    pu=[p for p in N['pump'] if p not in f and pm[p][0] in on];wc=[c for c in nx.connected_components(H) if any(N['pump'][p][0] in c for p in pu)];wet=set().union(*wc) if wc else set()
    return s,sorted(on),br,pu,sorted(wet),[p for p in pi if p[1] in wet]
def upper(F):
    s,on,br,pu,wet,pi=live(F)
    if not s: return value(F)
    ni={n:i for i,n in enumerate(on)};W=cp.Variable(len(on));C=cp.Variable(len(br));Z=cp.Variable(len(br));x=cp.Variable(len(N['load']));y=cp.Variable(len(pu)) if pu else None
    con=[W>=VL**2,W<=VU**2,x>=0,x<=1];P=[0]*len(on);Q=[0]*len(on)
    for k,(c,a,b,r,xx,bc) in enumerate(br):
        i,j=ni[a],ni[b];d=r*r+xx*xx;g,h=r/d,-xx/d;con.append(cp.SOC(W[i]+W[j],cp.hstack([2*C[k],2*Z[k],W[i]-W[j]])))
        pij=g*(W[i]-C[k])-h*Z[k];qij=-h*(W[i]-C[k])-g*Z[k]-bc/2*W[i];pji=g*(W[j]-C[k])+h*Z[k];qji=-h*(W[j]-C[k])+g*Z[k]-bc/2*W[j]
        P[i]+=pij;Q[i]+=qij;P[j]+=pji;Q[j]+=qji
        if c in SN: con+=[cp.SOC(SN[c],cp.hstack([pij,qij])),cp.SOC(SN[c],cp.hstack([pji,qji]))]
    ps=cp.Variable(len(s),nonneg=True);qs=cp.Variable(len(s));l=cp.Variable(len(s),nonneg=True)
    for k,c in enumerate(s):
        i=ni[SRC[c][0]];r,xx,_=imp(c);P[i]-=ps[k];Q[i]-=qs[k];con+=[cp.SOC(SN[c],cp.hstack([ps[k],qs[k]])),cp.SOC(l[k]+W[i],cp.hstack([2*ps[k],2*qs[k],l[k]-W[i]]))]
        E=W[i]+2*(r*ps[k]+xx*qs[k])+(r*r+xx*xx)*l[k];con+=[E>=TAP[-1]**2,E<=TAP[0]**2]
    for q,(n,p) in enumerate(N['load'].values()):
        if n in ni: P[ni[n]]+=p*x[q];Q[ni[n]]+=TPHI*p*x[q]
        else: con.append(x[q]==0)
    obj=.5*sum(p*x[q] for q,(n,p) in enumerate(N['load'].values()))/PT
    if pu:
        con+=[y>=0,y<=1];bal={n:0 for n in wet};z=cp.Variable(len(wet),nonneg=True);fl=cp.Variable(len(pi)) if pi else None
        for q,p in enumerate(pu): i=ni[pm[p][0]];P[i]+=pm[p][1]*y[q];Q[i]+=TM*pm[p][1]*y[q];bal[N['pump'][p][0]]+=N['pump'][p][1]*y[q]
        for q,p in enumerate(pi): bal[p[1]]-=fl[q];bal[p[2]]+=fl[q]
        for q,n in enumerate(wet): con+=[bal[n]==z[q],z[q]<=N['wdem'].get(n,0)]
        obj+=.5*cp.sum(z)/WT
    con+=[p==0 for p in P]+[q==0 for q in Q];pr=cp.Problem(cp.Maximize(obj),con);pr.solve(solver=cp.CLARABEL)
    return max(pr.value,pr.solver_stats.extra_stats.obj_val_dual if hasattr(pr.solver_stats.extra_stats,'obj_val_dual') and 0 else pr.value)
def lower(F,tap=None,warm=None):
    s,on,br,pu,wet,pi=live(F)
    if not s: return value(F) if value(F)<1e-9 else 0.,0,{},0
    ni={n:i for i,n in enumerate(on)};X=[];lo=[];hi=[];x0=[];g=[];gl=[];gu=[]
    def var(nm,a,b,z): v=ca.SX.sym(nm);X.append(v);lo.append(a);hi.append(b);x0.append(z);return v
    def add(e,a,b): g.append(e);gl.append(a);gu.append(b)
    V=[var('v',VL,VU,1.) for _ in on];A=[var('a',-1.5,1.5,0.) for _ in on];P=[0]*len(on);Q=[0]*len(on)
    def flow(vi,vj,t,r,xx,bc):
        d=r*r+xx*xx;gg,h=r/d,-xx/d;c=vi*vj*ca.cos(t);z=vi*vj*ca.sin(t);return gg*(vi*vi-c)-h*z,-h*(vi*vi-c)-gg*z-bc/2*vi*vi
    CUR=[]
    for c,a,b,r,xx,bc in br:
        i,j=ni[a],ni[b];p1,q1=flow(V[i],V[j],A[i]-A[j],r,xx,bc);p2,q2=flow(V[j],V[i],A[j]-A[i],r,xx,bc);P[i]+=p1;Q[i]+=q1;P[j]+=p2;Q[j]+=q2
        if c in SN: add((p1*p1+q1*q1)/SN[c]**2,0,1);add((p2*p2+q2*q2)/SN[c]**2,0,1)
        else: CUR.append((c,(p1*p1+q1*q1)/V[i]**2,(p2*p2+q2*q2)/V[j]**2))
    E=[];ref=set();G=nx.Graph();G.add_nodes_from(on);G.add_edges_from((b[1],b[2]) for b in br)
    for k,c in enumerate(s):
        i=ni[SRC[c][0]];r,xx,_=imp(c);e=var('e',*((TAP[-1],TAP[0]) if tap is None else (tap[c],tap[c])),1. if tap is None else tap[c]);E.append(e)
        cc=frozenset(nx.node_connected_component(G,SRC[c][0]));fix=cc not in ref;ref.add(cc);t=var('t',0. if fix else -1.5,0. if fix else 1.5,0.)
        p2,q2=flow(V[i],e,A[i]-t,r,xx,0);P[i]+=p2;Q[i]+=q2;add(-p2/SN[c],0,1);add((p2*p2+q2*q2)/SN[c]**2,0,1)
    obj=0
    for n,p in N['load'].values():
        if n in ni: v=var('x',0,1,.8);P[ni[n]]+=p*v;Q[ni[n]]+=TPHI*p*v;obj+=.5*p*v/PT
    wi={n:i for i,n in enumerate(wet)}
    if pu:
        H=[var('h',HMIN if N['wdem'].get(n,0)>0 else 0.,60.,40.) for n in wet];bal=[0]*len(wet)
        for p in pu:
            y=var('y',0,1,.4);i=ni[pm[p][0]];P[i]+=pm[p][1]*y;Q[i]+=TM*pm[p][1]*y;n,c=N['pump'][p];bal[wi[n]]+=c*y;add(H[wi[n]]-(20+40-10*y*y),-100,0)
        for _,a,b,K in pi:
            f=var('f',-9,9,.01);bal[wi[a]]-=f;bal[wi[b]]+=f;add(H[wi[a]]-H[wi[b]]-K*f*(f*f+1e-10)**.426,0,0)
        for n in wet:
            d=N['wdem'].get(n,0);z=var('z',0,d,.9*d);add(bal[wi[n]]-z,0,0);obj+=.5*z/WT
    for i in range(len(on)): add(P[i]/10,0,0);add(Q[i]/10,0,0)
    f=ca.nlpsol('s','ipopt',dict(x=ca.vertcat(*X),f=-obj,g=ca.vertcat(*g)),{'ipopt.print_level':0,'print_time':0,'ipopt.sb':'yes','ipopt.max_iter':400,'ipopt.tol':1e-9,'ipopt.bound_relax_factor':0.})
    r=f(x0=x0 if warm is None else warm,lbx=lo,ubx=hi,lbg=gl,ubg=gu);gv=np.array(r['g']).ravel();xv=np.array(r['x']).ravel();vio=max(0,(np.array(gl)-gv).max(),(gv-np.array(gu)).max(),(np.array(lo)-xv).max(),(xv-np.array(hi)).max())
    ev=np.array(ca.Function('e',[ca.vertcat(*X)],[ca.vertcat(*E)])(xv)).ravel()
    if tap is None:
        for d in(0,1,-1): # nearest integer taps, then one step up or down for all
            q=lower(F,{c:TAP[int(np.clip(np.argmin(abs(np.array(TAP)-e))+d,0,18))] for c,e in zip(s,ev)},xv)
            if d==0: best=q
            if q[1]<1e-6 and (q[0]>best[0] or best[1]>=1e-6): best=q
            if best[1]<1e-6 and best[0]>-float(r['f'])-2e-4: break
        return best[0],best[1],best[2],-float(r['f'])
    hv=np.array(ca.Function('h',[ca.vertcat(*X)],[ca.vertcat(*H)])(xv)).ravel() if pu else np.zeros(1);vv=np.array(ca.Function('v',[ca.vertcat(*X)],[ca.vertcat(*V)])(xv)).ravel()
    cu=np.array(ca.Function('c',[ca.vertcat(*X)],[ca.vertcat(*[ca.fmax(p,q) for _,p,q in CUR])])(xv)).ravel()**.5/(3**.5*23.)*1e3 if CUR else np.zeros(0)
    return -float(r['f']),vio,dict(cur={k[0]:round(float(z),2) for k,z in zip(CUR,cu)},vmin=vv.min(),vmax=vv.max(),hmin=min([hv[wi[n]] for n in wet if N['wdem'].get(n,0)>0],default=0) if pu else 0,taps=[TAP.index(tap[c])-9 for c in s]),0
def one(F):
    F=list(F);a=value(F);u=upper(F);l,v,d,c=lower(F);return [ [COMP[i] for i in F],a,u,l,v,c,d]
if __name__=='__main__':
    m=sys.argv[1];t0=time.time()
    if m=='test':
        for F in([],[CI['P_TF13LO']],[CI['P_TF2EG'],CI['P_TF3EG']],[CI['P_TF2EG'],CI['P_TF3EG'],CI['P_TF6EG']],[CI['P_TF2EG'],CI['P_TF3EG'],CI['P_TF5EG'],CI['P_TF6EG']],[CI['P_TF%dEG'%k] for k in(2,3,4,5,6)]):
            t=time.time();print(one(F),round(time.time()-t,2),flush=True)
    else:
        k,sh,ns=map(int,sys.argv[2:5]);L=[]
        for q,F in enumerate(itertools.combinations(range(NC),k)):
            if q%ns!=sh: continue
            try: L.append(one(F))
            except Exception as e: L.append([[COMP[i] for i in F],value(list(F)),None,None,str(e)[:80],0,{}])
        json.dump(L,open(f'out_v{k}_{sh}.json','w'),default=float)
        ok=[r for r in L if r[3] is not None and r[4]<1e-6];print('RESULT k',k,'shard',sh,'cases',len(L),'bad',len(L)-len(ok),[r for r in L if r not in ok][:5]);A=np.array([[r[1],r[2],r[3],r[6].get('hmin',99),r[6].get('vmin',9)] for r in ok])
        print('flow-upper max %.6f upper-lower max %.6f flow-lower max %.6f min pressure %.2f min voltage %.4f least lower %.6f  %.0f s'%((A[:,0]-A[:,1]).max(),(A[:,1]-A[:,2]).max(),(A[:,0]-A[:,2]).max(),A[:,3].min(),A[:,4].min(),A[:,2].min(),time.time()-t0));i=np.argsort(A[:,2]-A[:,1])[:4];[print(ok[j]) for j in i]
