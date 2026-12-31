"""Low-loss layout of module M4 (28 outputs): flat guides 1.2 um x 0.05 um (research/qlens-lowloss).  Same netlist and same settings as chip.py.
Layout of module M4 (28 outputs) from the verified netlist, written as GDSII, read back and compared with the 28 x 4 matrix of Section 13.
Every coupler, phase shifter and bend is a parametrized cell; the values that depend on the process are at the top (guide 0.50 x 0.20 um, from the mode solver in
research/qlens-chip-values).  86 elements have two couplers, an inner heater and a phase heater; the 70 elements that exchange two guides have three couplers and
two inner heaters, so that every element reaches its setting although the couplers are not exactly 50:50."""
import json,math,cmath,os,numpy as np,gdstk
NET=json.load(open('mesh28.json')); V=json.load(open('flat.json')); W=V['width_um']; GAP=V['gap_um']; LC=V['straight_length_um']; R=V['bend_radius_um']; WT=V['end_width_um'];
# phases of one element: element = diag(e^ia,e^ib) * B diag(e^{i 2t},1) B * diag(e^{i phi},1), B = 50:50 coupler; the phases a,b are passed on to the next element,
# those left at the 28 outputs do not change any intensity
FULL=json.load(open('mesh_full.json')); d_=np.exp(1j*np.array(FULL['exact_D_phase_values_rad'])); BS=np.array([[1,1j],[1j,1]])/math.sqrt(2)
MZ=lambda t:BS@np.diag([cmath.exp(2j*t),1])@BS
PH=[]
for r_ in reversed(FULL['rotations']):
    i_,j_=[q-1 for q in r_['modes_1based']]; A_=np.array([[complex(*c) for c in row] for row in r_['G_left_rows']]).conj().T@np.diag([d_[i_],d_[j_]])
    t=math.atan2(abs(A_[0,0]),abs(A_[0,1])); Z=MZ(t)      # |Z00| = sin t, |Z01| = cos t
    # A = diag(x,y) Z diag(p,1)
    big=abs(A_[0,1])>1e-9; x_=(A_[0,1]/Z[0,1] if big else 1.); x_/=abs(x_)
    p_=(A_[0,0]/Z[0,0]/x_ if abs(A_[0,0])>1e-9 else 1.); p_/=abs(p_)
    y_=(A_[1,0]/Z[1,0]/p_ if big else A_[1,1]/Z[1,1]); y_/=abs(y_)
    assert np.linalg.norm(np.diag([x_,y_])@Z@np.diag([p_,1])-A_)<1e-12
    PH.append((i_,t,cmath.phase(p_)%(2*math.pi))); d_[i_],d_[j_]=x_,y_
import sys; sys.path.insert(0,'../qlens-chip-values'); _c=os.getcwd(); os.chdir('../qlens-chip-values'); import robust; os.chdir(_c)
X_,S_=robust.build(np.zeros((len(robust.E),3))); assert robust.rowerr(X_)<1e-12
SET={}; SWAP={}
for m_ in range(28):
    seq=[(S_[n_],robust.swap[n_]) for n_,e_ in enumerate(robust.E) if e_[0]==m_]; ids=[n for n,e in sorted(enumerate(NET),key=lambda z:z[1][0]) if e[1]==m_]; assert len(seq)==len(ids)
    for n,(q,w_) in zip(ids,seq): SET[n]=tuple(0. if v>2*math.pi-1e-9 else v for v in q); SWAP[n]=w_
P=100.; HT=510.; D2=22.; _o=(P-(W+GAP))/2; _s=math.sqrt(4*R*_o-_o*_o); _t=math.sqrt(4*R*D2-D2*D2); COL=math.ceil(max(4*_s+2*LC+2*HT+20,2*_s+3*LC+4*_t+2*HT+10)/10)*10.; X0=1500.; LX,LY=2*X0+45*COL,6000.; NM=28; NC=45
Y=lambda i:LY/2+(13.5-i)*P; F=lambda i:LY/2+(13.5-i)*127.
off=(P-(W+GAP))/2; SL=math.sqrt(4*R*off-off*off)            # length of an S-bend of two arcs of radius R with the lateral shift off
def sbend(path,dy):
    a=math.acos(1-abs(dy)/(2*R)); s=1 if dy>0 else -1
    path.arc(R,-s*math.pi/2,-s*math.pi/2+s*a); path.arc(R,s*math.pi/2+s*a,s*math.pi/2)
def fan(path,y0,y1,L):
    dy=y1-y0
    if abs(dy)<1e-9: path.segment((L,0),relative=True); return
    r=(L*L/abs(dy)+abs(dy))/4; a=math.asin(min(1,L/(2*r))); s=1 if dy>0 else -1
    path.arc(r,-s*math.pi/2,-s*math.pi/2+s*a); path.arc(r,s*math.pi/2+s*a,s*math.pi/2)
lib=gdstk.Library('QLENS_M4',unit=1e-6,precision=1e-9); top=lib.new_cell('QLENS_M4_28'); top.add(gdstk.rectangle((0,0),(LX,LY),layer=99))
cols={}; S2=math.sqrt(4*R*D2-D2*D2); H2=(COL-2-2*SL-3*LC-4*S2)/2      # exchange element: inner separation 2*D2+W+GAP, two heaters of length H2
for n,(col,i,j,th) in enumerate(NET): assert j==i+1; cols.setdefault(int(col),{})[i]=n
assert max(cols)+1==NC
paths=[]; WW=V['wide_um']; TP=V['taper_um']
def wide(p,L):      # straight piece: widened to 3.6 um, the width for which the loss has been measured
    if L>2*TP+10: p.segment((TP,0),width=WW,relative=True); p.segment((L-2*TP,0),relative=True); p.segment((TP,0),width=W,relative=True)
    elif L>1e-9: p.segment((L,0),relative=True)
for m in range(NM):
    p=gdstk.RobustPath((0,F(m)),WT,layer=1,tolerance=2e-3,max_evals=20000); p.segment((200,0),width=W,relative=True); fan(p,F(m),Y(m),X0-200); cur=X0
    for c in range(NC):
        el=cols.get(c,{}); x=X0+c*COL
        if m in el or m-1 in el:
            up=(m-1 in el); n=el[m-1] if up else el[m]; dy=off if up else -off; d2=-D2 if up else D2        # the lower guide moves up, the upper one down
            if SWAP[n]:
                wide(p,x+1-cur); cur=x+COL-1; sbend(p,dy); p.segment((LC,0),relative=True)
                for q in range(2): sbend(p,d2); wide(p,H2); sbend(p,-d2); p.segment((LC,0),relative=True)
                sbend(p,-dy)
            else:
                wide(p,x+COL-(4*SL+2*LC+HT+2)-cur); cur=x+COL-1
                for q in range(2): sbend(p,dy); p.segment((LC,0),relative=True); sbend(p,-dy); wide(p,HT) if q==0 else p.segment((1,0),relative=True)
    wide(p,X0+NC*COL-cur); fan(p,Y(m),F(m),LX-200-(X0+NC*COL)); p.segment((LX,F(m)),width=WT); paths.append(p); top.add(p)
heat=0
def heater(x0,x1,y):
    global heat
    heat+=1; top.add(gdstk.rectangle((x0,y-1.5),(x1,y+1.5),layer=10))
    for s in (-1,1): top.add(gdstk.rectangle((x0,y+s*11-4),(x1,y+s*11+4),layer=11))       # trenches 7 to 15 um from the guide; substrate removed below by an isotropic etch through them
xm=lambda c:X0+(c+.5)*COL
for n,(c,i,j,th) in enumerate(NET):
    if SWAP[n]:
        x1=X0+c*COL+1+SL+LC+S2; y=Y(i)-off+D2; heater(x1+5,x1+H2-5,y); x2=x1+H2+2*S2+LC; heater(x2+5,x2+H2-5,y); top.add(gdstk.Label('E%03d inner1=%.12f inner2=%.12f'%(n+1,*SET[n]),(xm(c),Y(i)-P/2),layer=20))
    else:
        x=X0+(c+1)*COL-1-2*SL-LC-HT/2; heater(x-HT/2+5,x+HT/2-5,Y(i)); xs=X0+c*COL+5; w=COL-(4*SL+2*LC+HT+2)-15; heater(xs,xs+w,Y(i)); top.add(gdstk.Label('E%03d inner=%.12f phi=%.12f'%(n+1,*SET[n]),(xm(c),Y(i)-P/2),layer=20))
for m in range(NM): top.add(gdstk.Label(('S%d'%(m+1) if m<4 else 'V%d'%(m+1)),(0,F(m)),layer=21)); top.add(gdstk.Label('OUT%02d'%(m+1),(LX,F(m)),layer=21))
print('CHIP length %.1f mm, width %.1f mm, column %.0f um'%(LX/1e3,LY/1e3,COL)); lib.write_gds('QLENS_M4_28_outputs_low_loss.gds',max_points=4000); print('S-bend length',SL,S2,'coupler',LC,'heater lengths: phase',w,'inner',HT-10,'exchange',H2-10,'heaters',heat,'exchange elements',sum(SWAP.values()))
# ---- read back: geometry only
L=gdstk.read_gds('QLENS_M4_28_outputs_low_loss.gds'); t=[c for c in L.cells if c.name=='QLENS_M4_28'][0]; wg=[p for p in t.get_polygons() if p.layer==1]
u=gdstk.boolean(wg,[],'or',precision=1e-3); print('waveguide polygons after union',len(u))
grown=gdstk.offset(u,GAP/2-.005,join='round',use_union=True,precision=1e-3); print('after growing by almost half the gap',len(grown)); g2=gdstk.offset(u,GAP/2+.005,join='round',use_union=True,precision=1e-3); print('after growing by slightly more than half the gap',len(g2))
tr=[p for p in t.get_polygons() if p.layer==11]; hp=[p for p in t.get_polygons() if p.layer==10]; g4=gdstk.offset(u,3.,precision=1e-3); print('trenches',len(tr),'overlap of trenches with guides grown by 2 um',len(gdstk.boolean(tr,g4,'and',precision=1e-3)),'heaters',len(hp),'heater centred on a guide',sum(1 for p in hp if gdstk.boolean([p],u,'and',precision=1e-3)))
# couplers: places where two grown guides overlap
bb=[p.bounding_box() for p in u]; order=sorted(range(len(u)),key=lambda k:-u[k].points[np.argmin(u[k].points[:,0]),1]); G=[gdstk.offset(u[k],GAP/2+.01,precision=1e-3) for k in order]
found=[]
for a in range(len(G)-1):
    for o in gdstk.boolean(G[a],G[a+1],'and',precision=1e-3):
        (x0,_),(x1,_)=o.bounding_box(); found.append((a,(x0+x1)/2,x1-x0))
    if a+2<len(G): assert not gdstk.boolean(G[a],G[a+2],'and',precision=1e-3)
print('couplers found',len(found),'length min/max',min(f[2] for f in found),max(f[2] for f in found))
lab={}
for l in t.labels:
    if l.text.startswith('E'): lab[l.text.split()[0]]=(l.origin,[float(q.split('=')[1]) for q in l.text.split()[1:]])
el=[]
used=set()
for name,((x,y),th) in lab.items():
    a=int(round((Y(0)-P/2-y)/P)); two=sorted([k for k,f in enumerate(found) if f[0]==a and abs(f[1]-x)<COL/2],key=lambda k:found[k][1]); assert len(two)==(3 if SWAP[int(name[1:])-1] else 2),(name,two); used|=set(two); el.append((x,a,th,len(two)))
assert len(used)==len(found)==382
el.sort(key=lambda e:e[0]); T1=np.eye(NM,dtype=complex)
PS=lambda q:np.diag([cmath.exp(1j*q),1])
for x,a,(q1,q2),nc in el: T1[[a,a+1]]=(BS@PS(q2)@BS@PS(q1)@BS if nc==3 else BS@PS(q1)@BS@PS(q2))@T1[[a,a+1]]
C=T1[:,:4]; rows=[np.eye(4)[q]/math.sqrt(7) for q in range(4)]
for a in range(4):
    for b in range(a+1,4):
        for q in range(4): v=np.zeros(4,complex); v[a]=1; v[b]=1j**q; rows.append(v/math.sqrt(14))
Pm=[np.outer(v.conj(),v) for v in rows]; Qm=[np.outer(c.conj(),c) for c in C]; mt=[int(np.argmin([np.linalg.norm(p-q) for p in Pm])) for q in Qm]
print('READBACK largest deviation of a detected mode from Section 13',max(np.linalg.norm(Pm[mt[q]]-Qm[q]) for q in range(28)),'order',mt==list(range(28)),'isometry',np.linalg.norm(C.conj().T@C-np.eye(4)))
sv=np.linalg.svd(np.array([[np.trace(H@q).real for H in HB] for q in Qm]) if 0 else np.array([np.concatenate([np.diag(q).real,[math.sqrt(2)*q[a,b].real for a in range(4) for b in range(a+1,4)],[math.sqrt(2)*q[a,b].imag for a in range(4) for b in range(a+1,4)]]) for q in Qm]),compute_uv=False); print('READBACK smallest singular value',sv.min(),'1/7 =',1/7)
A=sorted([[int(c),i,j] for c,i,j,th in NET]); Bk=sorted([int(round((x-xm(0))/COL)),a,a+1] for x,a,*_ in el); print('NETLIST equal',A==Bk,len(A))
import csv; f=open('QLENS_M4_low_loss_heater_settings.csv','w'); wr=csv.writer(f); wr.writerow(['element','column','upper mode','type','heater 1 (rad)','heater 2 (rad)'])
for n,(c,i,j,th) in enumerate(NET): wr.writerow([n+1,int(c)+1,i+1,'exchange: inner, inner' if SWAP[n] else 'splitter: inner, phase','%.9f'%SET[n][0],'%.9f'%SET[n][1]])
f.close()

# ---- loss of the light on its way through the mesh, from the loss measured at 3.6 um and the largest possible ratio of the narrow guide (research/qlens-lowloss/flat.py rough)
def through(an,aw):     # dB/cm of narrow and wide pieces; returns transmitted power of the four inputs
    A=lambda n,w:10**(-(n*an+w*aw)*1e-4/20); narrow={2:4*SL+2*LC+4*TP,3:2*SL+3*LC+4*S2+4*TP}; T=np.eye(NM,dtype=complex)*A(2*X0,0)
    bycol={}
    for x,a,(q1,q2),nc in el: bycol.setdefault(int(round((x-xm(0))/COL)),[]).append((a,q1,q2,nc))
    for c in range(NC):
        act={}
        for a,q1,q2,nc in bycol.get(c,[]): T[[a,a+1]]=(BS@PS(q2)@BS@PS(q1)@BS if nc==3 else BS@PS(q1)@BS@PS(q2))@T[[a,a+1]]; act[a]=act[a+1]=narrow[nc]
        T*=np.array([A(act.get(m,0.),COL-act.get(m,0.)) for m in range(NM)])[:,None]
    C=T[:,:4]; return np.linalg.eigvalsh(C.conj().T@C)
for nm,an,aw in (('0.026 dB/cm, all of it at the faces or in the core',.026*V['ratio_face'],.026),('0.026 dB/cm, all of it at the side walls',.026*V['ratio_wall'],.026),('0.083 dB/cm, all of it at the side walls',.083*V['ratio_wall'],.083)): t_=through(an,aw); print('LOSS measured',nm,': narrow guide %.3f dB/cm; transmission of the mesh between %.3f and %.3f'%(an,t_[0],t_[-1]))
