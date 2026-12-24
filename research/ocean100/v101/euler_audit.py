"""OCEAN-100 V101 private pinned caloric reconstruction."""
import base64,zlib,pathlib,hashlib,subprocess,json,math,csv,sys,re,platform
P=pathlib.Path('ocean101-results').resolve();P.mkdir(exist_ok=True)
exe=pathlib.Path(sys.argv[1]).resolve();db=pathlib.Path(sys.argv[2]).resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(db)=='dada3271bb67d249b99c93fef870134e9cb342fc5e6aa94796fd33cacc3383ba'
base=zlib.decompress(base64.b64decode('eNrVVE2P2zYQvftXDHJKg9olKVKi0JPjCLFRf2xtea8GLdEWAVlyRTqt++s7lHYtOwiSPRXISW+GI3LmvUems3SewGqSjJdDSgg8ixBM5fSxUU7nYHKtSvgbcTOsq/IK6xWoKocAsuZqnSpL869uANFR28EmmSeTNPm0W23Tp20KdAAwPJhSg9WlznDDkbNffLLRVjs4qNJqHxbmWOzOjc6MNXUFrrm0aWtOl1K5h5TDXu4ife6Durw81J6nN+j06axxpEvT/9xOdYvwR5PtrGt0dXTFLZ0Vqjnq3V6Vqsr6f12Ns1tYKlgcYaJgUsLmffhL1zR8vp7t5QTjqrjmjcF+k7OtTx5M9T/qNfmHQRJaNFWl/3w0Nivqg4efS3XZd4tpoSvV5B4uTKP2xtf6g/RfF8T7xlxOu3OhrLb/x8HbTbLePW2Xk2knb6FVbqqjBTVlqxeFGoeAEujKxpP0/TtcfNfSo6t8sFnNt+lstQQK9lq5QjuToUVUqwgWebWACUSXyjgLp+NvcwxyXVnjrkBHpF1EfSV0AmGEWlAakGhEQy4FiUIeUxJHXOIaikQDQRChVpy2oARGKJbLQFAeM1yWMe7LcM1LCSzC66AsbFZ8sE5wiK5hvADopJP2Nuwc5O8Dsps5bAF3le6cw0lZCwWu1IfDr7BKFlDVDjLdOHMwOsczkBAYMjbiUUQlIREJsPsIWxEkDIWUkuEsPBZhhFCEknJGJCUca+K4HRfPGpIRITQIZSwizkJChYhEGJOA0DiMOKVhLDmNMMTpJO6OfISRH5EONuPnBG53hg2S5adB+tVrsHheP150+js0+lR/Qa8dO6/56VV1hazGG+bQCX5Pk1tvlIft/9zO5rOP69l2sXuajjfJBnwfL44l4DXpfdvFN/d24b2Hu0zv5JeKzs9dcOfqLnHn7S5x5/Au0fu8TdxkZ6+CecuzaCQYkzSOWRxKGTK0G4+DAOmmURgzgSIxhDygUkQxRXGwhnzNePA2xlnPuH6lw3NedKN6+H3qg29RH/ws1O/SZPGUrMfpdp20Xd+pEtyrwj9QYB/IiAkgI9QBAgyIGMyWk3WySJbpeL57/XPTveOPevC36RH0euz7KX8sA/+WDPynlMF3LXoZ+L0MnnMQnvqg+zCf8o+vZDLCh+7tgohWkP8AHR6F0Q==')).decode()
assert hashlib.sha256(base.encode()).hexdigest()=='98178602e48fc41a9db3d73389d52c41ed63d95c36828f7f534fd686fda69ac8'
cases=[('C1_in',2,25,.5950511252402),('C1_out',3,25,.09887459305914),('C2_in',3,0,.09887459305914),('C2_out',4,0,.009791746579291),('C3_in',4,5,.009791746579291),('C3_out',5,5,6.535542457969e-7)]
sp=['H2O','Na+','Mg+2','Ca+2','Cl-','SO4-2','H+']
els=['Na','Mg','Ca','Cl','S(6)','H','O','charge']
ph=['Gypsum','Anhydrite','Epsomite','Hexahydrite','Kieserite','Halite','Bischofite','Glauberite','Thenardite','Mirabilite']
keys=['node','factor','target_C','water_kg']+['N_'+x for x in els]+['LA_'+x for x in sp]+['LK_'+x for x in ph]+['m_H','m_OH']
expr=['TC','TOT("water")']+['TOTMOLE("'+x+'")' for x in els]+['LA("'+x+'")' for x in sp]+['LK_PHASE("'+x+'")' for x in ph]+['MOL("H+")','MOL("OH-")']
def execute(name,deck,expect):
    d=P/name;d.mkdir(exist_ok=True);(d/'input.pqi').write_text(deck)
    with (d/'cli.log').open('w') as log:
        r=subprocess.run([str(exe),'input.pqi','output.txt',str(db)],cwd=d,stdout=log,stderr=subprocess.STDOUT,timeout=90)
    txt=(d/'cli.log').read_text(errors='replace')+(d/'output.txt').read_text(errors='replace')
    assert r.returncode==0 and 'PHREEQC_3.9.1' in txt and not re.search(r'^\s*ERROR\s*:',txt,re.M),(name,txt[-2500:])
    bh=sha(d/'selected.tsv')
    assert bh=='9aa532c0b43af31f69bb2cca39a9a19cbdb8c205f3baa3ff900767cafe16cd4e',(name,bh)
    raw=[line.split() for line in (d/'euler.tsv').read_text().splitlines() if line.strip()]
    vals=[]
    for a in raw:
        try: v=list(map(float,a))
        except ValueError: continue
        assert len(v)==len(keys) and all(math.isfinite(x) for x in v),(name,len(v),len(keys))
        vals.append(dict(zip(keys,v)))
    assert len(vals)==expect,(name,len(vals),expect)
    with (d/'canonical.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(vals)
    print('EXECUTED',name,len(vals),'warnings',len(re.findall(r'^\s*WARNING\s*:',txt,re.M)),flush=True)
    return vals
def series(name,sol,T,m,pure=False):
    factors=[1] if pure else [1,128,1024,8192,65536,1048576]
    off=[0,.003125,.00625,.0125,.025,.0375,.05,.075,.1,.15,.2] if T==0 else [-.1,-.05,-.025,-.0125,-.00625,-.003125,0,.003125,.00625,.0125,.025,.05,.1]
    deck=base+'\nSELECTED_OUTPUT 1\n -active false\n'
    if pure:
        deck+='SOLUTION 99 pure-water blank\n temp '+str(T)+'\n pH 7 charge\n units mol/kgw\n water 1\nEND\n'
    deck+='SELECTED_OUTPUT 90\n -file euler.tsv\n -reset false\n -high_precision true\n -user_punch true\nEND\n'
    for j,fac in enumerate(factors):
        x=m/.018016*(fac-1)
        for v in off:
            tt=T+v
            deck+='\nTITLE V101 '+name+' '+str(j)+' '+str(tt)+'\nUSER_PUNCH 90\n -headings '+' '.join(keys)+'\n -start\n 10 PUNCH '+str(j)+', '+str(fac)+', '+', '.join(expr)+'\n -end\nUSE solution '+str(sol)+'\nUSE equilibrium_phases none\nUSE gas_phase none\nUSE kinetics none\nUSE solid_solutions none\nUSE exchange none\nUSE surface none\nINCREMENTAL_REACTIONS false\nREACTION 90\n H2O 1\n '+format(x,'.17g')+'\nREACTION_TEMPERATURE 90\n '+format(tt,'.8f')+'\nEND\n'
    return execute(name,deck,len(factors)*len(off))
R=8.31446261815324
def dval(v,T,h):
    def f(t):
        z=min(v,key=lambda q:abs(q[0]-t))
        assert abs(z[0]-t)<1e-8
        return z[1]
    if T==0:return (-3*f(T)+4*f(T+h)-f(T+2*h))/(2*h)
    return (f(T+h)-f(T-h))/(2*h)
def dR(v,T,h):return (4*dval(v,T,h)-dval(v,T,2*h))/3
def calc(rows,T):
    nodes=sorted(set(int(r['node']) for r in rows));a=[]
    for j in nodes:
        v=[r for r in rows if r['node']==j]
        z=min(v,key=lambda r:abs(r['target_C']-T))
        na,mg,ca,cl,s,H,O,charge=[z['N_'+k] for k in els]
        w=O-4*s;acid=H-2*w
        acid_charge=cl+2*s-na-2*mg-2*ca
        coeff=[w,na,mg,ca,cl,s,acid_charge]
        D={k:dR([(r['target_C'],r[k]) for r in v],T,.003125) for k in keys if k.startswith(('LA_','LK_'))}
        E={k:dR([(r['target_C'],r[k]) for r in v],T,.00625) for k in D}
        fac=-R*(T+273.15)**2*math.log(10)
        F=fac*sum(c*D['LA_'+k] for c,k in zip(coeff,sp));F2=fac*sum(c*E['LA_'+k] for c,k in zip(coeff,sp))
        a.append({'factor':z['factor'],'T_C':T,'water_component_mol':w,'acid_component_mol':acid,'neutral_acid_component_mol':acid_charge,'charge':charge,'charge_identity_residual':acid-acid_charge-charge,'master_coeff':coeff,'F_J':F,'F_coarse_J':F2,'F_stencil_difference_J':F-F2,'aw':10**z['LA_H2O'],'d_ln_aw_dT':math.log(10)*D['LA_H2O'],'m_H':z['m_H'],'m_OH':z['m_OH'],'solid_reduced_h_J_mol':{k:fac*D['LK_'+k] for k in ph},'max_inventory_variation':max(abs(r['N_'+s]-z['N_'+s]) for r in v for s in els[:-1])})
    return a
out={}
for name,sol,T,m in cases:
    out[name]=calc(series(name,sol,T,m),T)
    print('EULER',name,json.dumps(out[name]),flush=True)
for T in [0,5,25]:
    name='pure_'+str(T)
    out[name]=calc(series(name,99,T,1,True),T)
    print('PURE',name,json.dumps(out[name]),flush=True)
result={'source_commit':'992c7ec919828ed3edc5ffd2b02a2695e4e0ad4e','database_sha256':sha(db),'engine_sha256':sha(exe),'environment':platform.platform(),'python':sys.version,'endpoint_series':out,'scope':'Numerical Gibbs-Helmholtz Euler diagnostic; no rigorous derivative or model-validity certificate.'}
(P/'certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print('CERTIFICATE',sha(P/'certificate.json'))
