"""Shelby County test bed: read the published InfraRisk files and reduce them to nodes, links, sources, loads."""
import json,re,sys
import networkx as nx
def load(S):
    o=json.load(open(S+'/power/power.json'))['_object']
    def T(k):
        q=json.loads(o[k]['_object']); return [dict(zip(q['columns'],r),_i=i) for i,r in zip(q['index'],q['data'])]
    U=nx.Graph(); U.add_nodes_from(b['_i'] for b in T('bus'))
    for s in T('switch'): U.add_edge(s['bus'],s['element'])
    c={};[c.update({b:'P%d'%k for b in comp}) for k,comp in enumerate(sorted(nx.connected_components(U),key=min))]
    src={};load_={};link=[];mot={}
    eg={c[e['bus']]:e['name'] for e in T('ext_grid')}
    for t in T('trafo'):
        a,b=c[t['hv_bus']],c[t['lv_bus']]
        if a in eg: src[t['name']]=(b,t['sn_mva'])
        elif b in eg: src[t['name']]=(a,t['sn_mva'])
        else: link.append((t['name'],a,b,'trafo',None))
    for l in T('line'): link.append((l['name'],c[l['from_bus']],c[l['to_bus']],'line',l['length_km']))
    for l in T('load'): load_[l['name']]=(c[l['bus']],l['p_mw'])
    for m in T('motor'): mot[m['name']]=(c[m['bus']],m['pn_mech_mw'])
    sec={};cur=None
    for ln in open(S+'/water/water.inp'):
        ln=ln.split(';')[0].strip()
        if ln.startswith('['): cur=ln;sec[cur]=[];continue
        if ln: sec[cur].append(ln.split())
    dem={r[0]:float(r[2]) for r in sec['[JUNCTIONS]']}
    pipe=[(r[0],r[1],r[2],'pipe',float(r[3])/1000) for r in sec['[PIPES]'] if r[0].startswith('W_PMA') and r[1] in dem and r[2] in dem and float(r[3])>100]
    curve={r[0]:float(r[1]) for r in sec['[CURVES]']}
    pump={r[0]:(r[2],curve[r[4]]) for r in sec['[PUMPS]']}
    dep=dict(l.strip().split(',') for l in open(S+'/dependencies.csv').read().split('\n')[1:] if l.strip())
    return dict(src=src,load=load_,plink=link,motor=mot,wdem={k:v for k,v in dem.items() if v>0},pipe=pipe,pump=pump,dep=dep)
if __name__=='__main__':
    N=load(sys.argv[1]);G=nx.MultiGraph()
    for l in N['plink']: G.add_edge(l[1],l[2],n=l[0])
    print({k:len(v) for k,v in N.items()},G.number_of_nodes(),nx.number_connected_components(G),nx.is_forest(nx.Graph(G)))
    print(N['src']);print(N['motor']);print(sum(c for _,c in N['src'].values()),sum(c for _,c in N['load'].values()))
    print({k:G.degree(v[0]) for k,v in N['motor'].items()},{l[3]:0 for l in N['plink']})
    W=nx.Graph([(a,b) for _,a,b,_,_ in N['pipe']]);print(W.number_of_nodes(),nx.number_connected_components(W),len(list(nx.bridges(W))),sum(N['wdem'].values()),sum(c for _,c in N['pump'].values()),N['pump'])
    by=[ (m,[l[0] for l in N['plink'] if v[0] in l[1:3]]) for m,v in N['motor'].items()];print(by)
