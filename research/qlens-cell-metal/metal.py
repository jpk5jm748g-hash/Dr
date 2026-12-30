"""Complete M9 cell with aluminium clamp flanges, one-turn copper coil, graphite gaskets and fluoroelastomer face seals (beam, waist 15 mm; plane wave)."""
from cell import *
M=1e5j   # metal: |eps| large; field inside -> 0
class Full(Cell):
    def __init__(s,plasma=True,metal=M,p=7,h=1.,eo=6.+.3j,hard=True):
        super().__init__(p=p,plasma=plasma)
        # mesh lines on all material faces
        re=sub([0,25,30,32.69,35.31,40,42,44,48,50,62,s.R1,s.R1+12],[5*h,2.5*h,2.7*h,2.7*h,2.4*h,2*h,2*h,4*h,2*h,3*h,4*h,4*h])
        zz=sub([0,2,3.27,5,10.13,10.6,15,s.Z1,s.Z1+12] if s.Z1>15 else [0,2,3.27,5,10.13,10.6,15,18,30],[2*h,1.3*h,1.8*h,2.6*h,.5*h,2.2*h,3*h,4*h]); s.Z1=zz[zz>=16-1e-9].min() if s.Z1<=15 else s.Z1; s.Z1=max(s.Z1,18.) if 18. in zz else s.Z1
        ze=np.concatenate([-zz[::-1],zz[1:]]); s.r=D1(re,p,p+4); s.z=D1(ze,p,p+4); r,z=s.r.x/K0,s.z.x/K0; sig=5.
        t=np.clip((r-s.R1)/12,0,1); s.hr=1+1j*sig*t**2; s.rt=s.r.x+1j*sig*K0*12*t**3/3; t=np.clip((abs(z)-s.Z1)/12,0,1); s.hz=1+1j*sig*t**2
        s.pc=[]; az=abs(z); I=lambda a,b:((az>a)&(az<b))*1.; J=lambda a,b:((r>a)&(r<b))*1.
        if plasma: s.pc.append((np.where(r<30,-(np.pi/2)*np.maximum(cs(np.minimum(r,30)),0)/(1+1j*nuw),0),np.where(az<5,np.cos(np.pi*z/10),0)))
        s.pc+= [((r<48)*(EPS_W-1),I(5,10.13)),(J(30,62)*(EPS_R-1),I(0,5))]
        if hard: s.pc+=[(J(32.69,35.31)*(eo-EPS_R),I(3.27,5)),(J(40,44)*metal,I(-1,2)),(J(42,48)*metal,I(10.13,10.6)),(J(50,62)*metal,I(5,10.13)),(J(42,62)*metal,I(10.6,15)),(J(48,50)*metal,I(10.13,10.6)),(J(50,62)*metal,I(10.13,10.6))]
        s.rq,s.zq=r,z
def one(sn,kw):
    o={}
    for nm in ('empty','full'):
        c=Full(plasma=nm=='full',**kw); t=time.time(); e=c.solve(1,sn); fr,fp,fz=c.inc3(1,sn); j=np.argmin(abs(c.zq-15.5)); W=c.r.w*c.r.x*(abs(fp[:,j])**2)*(c.rq<25); f=1j*(e[0]+fr)+e[1]+fp; ic=1j*fr+fp; q=f[:,j]/ic[:,j]; o[nm]=(np.sum(W*q)/W.sum(),q); o['w']=W; o['r']=c.rq
    a,b=o['full'][0],o['empty'][0]; x=a/b; print(sn,{k:v for k,v in kw.items()},'n',c.n,'empty %.4f %.4f full %.4f %.4f ratio %.4f %.4f'%(abs(b),np.angle(b),abs(a),np.angle(a),abs(x),np.angle(x)),'%.0fs'%(time.time()-t),flush=True); return o
if __name__=='__main__':
    R={}
    c=Full(); print('Z1',c.Z1,'z edges',c.z.e.min()/K0,c.z.e.max()/K0,'r',c.r.e.max()/K0)
    b=('beam',15.)
    ref=one(b,dict(hard=False)); al=None
    # bare plasma on the same plane
    C=Cell(p=7,win=False,ring=False); e=C.solve(1,b); fr,fp,fz=C.inc3(1,b); j=np.argmin(abs(C.zq-15.5)); f=1j*(e[0]+fr)+e[1]+fp; ic=1j*fr+fp; W=C.r.w*C.r.x*abs(fp[:,j])**2*(C.rq<25); qa=f[:,j]/ic[:,j]; v=np.sum(W*qa)/W.sum(); print('bare plasma',abs(v),np.angle(v))
    for kw in ({},dict(p=8),dict(metal=1e7j),dict(eo=9.+.9j),dict(eo=3.+.05j)):
        o=one(b,kw); d=np.angle(o['full'][1]/o['empty'][1])-np.interp(o['r'],C.rq,np.angle(qa)); A=abs(o['full'][1]/o['empty'][1])/np.interp(o['r'],C.rq,abs(qa))-1; W=o['w']; m=np.sum(W*d)/W.sum(); print('   profile diff rms phase %.4f amp %.4f'%(np.sqrt(np.sum(W*(d-m)**2)/W.sum()),np.sqrt(np.sum(W*A*A)/W.sum())),flush=True)
    one(('beam',12.),{}); one(('beam',20.),{}); one(0.,{})
