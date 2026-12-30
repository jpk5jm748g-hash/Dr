"""Layout of module M4 (28 outputs) from the verified netlist, written as GDSII, read back and compared with the 28 x 4 matrix of Section 13.
Every coupler, phase shifter and bend is a parametrized cell; the two foundry-dependent numbers (coupler length, waveguide width) are at the top."""
import json,math,numpy as np,gdstk
NET=json.load(open('mesh28.json')); W=.50; GAP=.30; LC=30.; R=100.; P=250.; COL=1100.; LX,LY=64000.,14000.; NM=28; NC=45
Y=lambda i:LY/2+(13.5-i)*P; F=lambda i:LY/2+(13.5-i)*127.; X0=7250.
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
cols={}
for n,(col,i,j,th) in enumerate(NET): assert j==i+1; cols.setdefault(int(col),{})[i]=(n,th)
assert max(cols)+1==NC
paths=[]
for m in range(NM):
    p=gdstk.FlexPath([(0,F(m)),(200,F(m))],W,layer=1,tolerance=1e-3) if 0 else gdstk.RobustPath((0,F(m)),W,layer=1,tolerance=2e-3,max_evals=20000)
    p.segment((200,0),relative=True); fan(p,F(m),Y(m),X0-200)
    for c in range(NC):
        el=cols.get(c,{}); x=X0+c*COL
        if m in el or m-1 in el:
            up=(m-1 in el); dy=off if up else -off        # the lower guide moves up, the upper one down
            p.segment((x+COL/2-(2*SL+LC+100),Y(m)))
            for q in range(2): sbend(p,dy); p.segment((LC,0),relative=True); sbend(p,-dy); p.segment((200 if q==0 else 1,0),relative=True)
        p.segment((x+COL,Y(m)))
    fan(p,Y(m),F(m),LX-200-(X0+NC*COL)); p.segment((LX,F(m))); paths.append(p); top.add(p)
heat=0
for n,(c,i,j,th) in enumerate(NET):
    x=X0+c*COL+COL/2; top.add(gdstk.rectangle((x-90,Y(i)-2),(x+90,Y(i)+2),layer=10)); xs=X0+c*COL+5; w=x-(2*SL+LC+100)-xs-5
    top.add(gdstk.rectangle((xs,Y(i)-2),(xs+w,Y(i)+2),layer=10)); heat+=2
    top.add(gdstk.Label('E%03d theta=%.12f'%(n+1,th),(x,Y(i)-P/2),layer=20))
for m in range(NM): top.add(gdstk.Label(('S%d'%(m+1) if m<4 else 'V%d'%(m+1)),(0,F(m)),layer=21)); top.add(gdstk.Label('OUT%02d'%(m+1),(LX,F(m)),layer=21))
lib.write_gds('QLENS_M4_28_outputs.gds',max_points=4000); print('S-bend length',SL,'heater phase length',w,'heaters',heat)
# ---- read back: geometry only
L=gdstk.read_gds('QLENS_M4_28_outputs.gds'); t=[c for c in L.cells if c.name=='QLENS_M4_28'][0]; wg=[p for p in t.get_polygons() if p.layer==1]
u=gdstk.boolean(wg,[],'or',precision=1e-3); print('waveguide polygons after union',len(u))
grown=gdstk.offset(u,GAP/2-.005,join='round',use_union=True,precision=1e-3); print('after growing by almost half the gap',len(grown)); g2=gdstk.offset(u,GAP/2+.005,join='round',use_union=True,precision=1e-3); print('after growing by slightly more than half the gap',len(g2))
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
    if l.text.startswith('E'): lab[l.text.split()[0]]=(l.origin,float(l.text.split('=')[1]))
el=[]
used=set()
for name,((x,y),th) in lab.items():
    a=int(round((Y(0)-P/2-y)/P)); two=[k for k,f in enumerate(found) if f[0]==a and abs(f[1]-x)<COL/2]; assert len(two)==2,(name,two); used|=set(two); el.append((x,a,th))
assert len(used)==len(found)==312
el.sort(); M=np.eye(NM,dtype=complex)
B=lambda th:np.array([[math.cos(th),-math.sin(th)],[math.sin(th),math.cos(th)]])
T1=np.eye(NM)
for x,a,th in el: T1[[a,a+1]]=B(th)@T1[[a,a+1]]
print('READBACK |T| row norms of the 4 input columns', np.round(np.sum(T1[:,:4]**2,1)*7,6)[:28].tolist())
json.dump(sorted([[int(round((x-X0-COL/2)/COL)),a,a+1,th] for x,a,th in el]),open('/tmp/back.json','w'))
A=sorted([[int(c),i,j,round(th,12)] for c,i,j,th in NET]); Bk=sorted([[c,i,j,round(th,12)] for c,i,j,th in json.load(open('/tmp/back.json'))]); print('NETLIST equal',A==Bk,len(A))
