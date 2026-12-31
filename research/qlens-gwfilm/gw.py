"""Film of a passing gravitational wave from public strain data (GWOSC): direction, both polarizations, error, null stream."""
import json,sys,urllib.request,numpy as np,math,io,h5py
from scipy.signal import welch
from scipy.signal.windows import tukey
ev,cat,fl,fh=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]); c=299792458.
D={'H1':((-2161414.92636,-3834695.17889,4600350.22664),(-.22389266154,.79983062746,.55690487831),(-.91397818574,.02609403989,-.40492342125)),
   'L1':((-74276.0447238,-5496283.71971,3224257.01744),(-.95457412153,-.14158077340,-.26218911324),(.29774156894,-.48791033647,-.82054461286)),
   'V1':((4546374.0990,842989.697626,4378576.96241),(-.70045821479,.20848948619,.68256166277),(-.05379255368,-.96908180549,.24080451708))}
get=lambda u:urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=120).read()
GPS={'GW170814':(1186741861.5,'O2'),'GW190412':(1239082262.1,'O3a'),'GW190814':(1249852257.0,'O3a'),'GW200129_065458':(1264316116.4,'O3b'),'GW200311_115853':(1267963151.3,'O3b')}
import time
t0,run=GPS[ev]; print('EVENT',ev,'GPS',t0); ifo=['H1','L1','V1']; X={}; st=int(t0)//4096*4096
def fetch(names):
    for a in range(8):
        for u in names:
            try: return u,get(u)
            except Exception as e: print('retry',u,repr(e)[:90],flush=True)
        time.sleep(45)
    raise SystemExit('no data')
import re
page=None
for h in('dcc.ligo.org','dcc-lho.ligo.org','dcc-llo.ligo.org','dcc-backup.ligo.org')*2:
    try: page=get(f'https://{h}/P1700341/public').decode('latin1'); host=h; break
    except Exception as e: print('retry',h,repr(e)[:80],flush=True)
links=re.findall(r'href="([^"]+\.hdf5)"',page); print('LINKS',host,len(links),links[:3])
for k in ifo:
    l=[x for x in links if f'{k[0]}-{k}_' in x and '_4_V1' in x and not x.endswith('-32.hdf5')][0]; u=l if l.startswith('http') else f'https://{host}'+l
    b=get(u); f=h5py.File(io.BytesIO(b),'r'); st=int(u.split('-')[-2]); X[k]=(np.nan_to_num(f['strain/Strain'][:]),st); print('FILE',k,u,'offset of the event',t0-st)
    a,b=map(np.array,D[k][1:]); print('GEOM',k,'arms',round(np.linalg.norm(a),6),round(np.linalg.norm(b),6),round(a@b,6),'radius km',round(np.linalg.norm(D[k][0])/1e3,1))
fs=4096; Tn=4; n=fs*Tn; fr=np.fft.rfftfreq(n,1/fs); band=(fr>=fl)&(fr<=fh); df=1/Tn
P={}
for k in ifo:
    x,g=X[k]; i0=int(round((t0-g)*fs)); lo=max(0,i0-256*fs); hi=min(len(x),i0+256*fs); seg=np.concatenate([x[lo:i0-4*fs],x[i0+4*fs:hi]]); seg=seg[np.isfinite(seg)]
    P[k]=welch(seg,fs,window='hann',nperseg=n,noverlap=n//2,average='median')[1]
def seg(k,t,w=None):      # whitened spectrum of 4 s around t, normalised to unit variance of real and imaginary part together = 1
    x,g=X[k]; i=int(round((t-g)*fs)); y=x[i-n//2:i+n//2]*tukey(n,.25)
    return np.fft.rfft(y)/fs*np.exp(0j)*np.where(band,1/np.sqrt(P[k]*Tn/2),0)
def twin(z,h):            # restrict a band-limited spectrum to |t|<h around the centre
    y=np.fft.irfft(z,n); u=(np.arange(n)-n//2)/fs; w=np.clip((h+.02-abs(u))/.02,0,1); return np.fft.rfft(y*w)*np.where(band,1,0)
pos=np.array([D[k][0] for k in ifo]); ten=np.array([.5*(np.outer(D[k][1],D[k][1])-np.outer(D[k][2],D[k][2])) for k in ifo])
def ant(nv):              # nv = direction of propagation; polarization tensors
    e=np.array([0,0,1.]) if abs(nv[2])<.95 else np.array([1.,0,0]); p=np.cross(nv,e); p/=np.linalg.norm(p); q=np.cross(nv,p); ep=np.outer(p,p)-np.outer(q,q); ex=np.outer(p,q)+np.outer(q,p); return np.einsum('kij,ij->k',ten,ep),np.einsum('kij,ij->k',ten,ex)
sq=np.array([np.sqrt(P[k]) for k in ifo]); ref=sq[0][band].min()
fb=fr[band]
def frame(nv):
    Fp,Fx=ant(nv); A=np.stack([Fp[:,None]*ref/sq[:,band],Fx[:,None]*ref/sq[:,band]],1)      # det,pol,f
    M=np.einsum('kaf,kbf->ab',A,A); w,V=np.linalg.eigh(M); V=V[:,::-1]; return np.einsum('kaf,ab->kbf',A,V),V,w[::-1]
def project(nv,Z):        # Z: whitened spectra det x f(band), time zero at the centre of the earth
    A,V,w=frame(nv); d=Z*np.exp(2j*np.pi*fb[None]*(pos@nv)[:,None]/c); M=np.einsum('kaf,kbf->fab',A,A); Mi=np.linalg.inv(M); r=np.einsum('kaf,kf->fa',A,d); h=np.einsum('fab,fb->fa',Mi,r); fit=np.einsum('kaf,fa->kf',A,h); return h,Mi,d-fit,d,V,w
def sky(Z,N=6000):
    i=np.arange(N)+.5; z=1-2*i/N; ph=np.pi*(1+5**.5)*i; G=np.stack([np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z],1); E=[]
    for g in G: h,Mi,res,d,V,w=project(g,Z); E.append((abs(res)**2).sum())
    return G,np.array(E)
H=.12 if ev!='GW190412' else .15
# centre of the signal: largest coincident power
Zc={k:seg(k,t0) for k in ifo}; y={k:np.fft.irfft(Zc[k],n)*np.sqrt(n) for k in ifo}; u=(np.arange(n)-n//2)/fs; m=abs(u)<.3; pw=sum(np.convolve(y[k]**2,np.ones(int(.03*fs)),'same') for k in ('H1','L1')); tc=t0+u[m][np.argmax(pw[m])]; print('CENTRE',round(tc-t0,4),'s from the catalogue time; largest whitened amplitude',{k:round(float(abs(y[k][m]).max()/y[k][abs(u)>.5][:].std()),2) for k in ifo})
W=lambda t:np.array([twin(seg(k,t),H)[band] for k in ifo])
Z=W(tc); G,E=sky(Z); b=np.argsort(E)[:12]
# refine around the best
def refine(Z,g0):
    best=(1e99,None); 
    for g1 in g0:
        g=g1; st=.03; cur=(abs(project(g,Z)[2])**2).sum(); a=np.cross(g,[.3,.5,.8]); a/=np.linalg.norm(a)
        while st>5e-4:
            a=np.cross(g,[.3,.5,.8]); a/=np.linalg.norm(a); bb=np.cross(g,a); ok=False
            for q in range(8):
                gg=g+st*(math.cos(q*math.pi/4)*a+math.sin(q*math.pi/4)*bb); gg/=np.linalg.norm(gg); e=(abs(project(gg,Z)[2])**2).sum()
                if e<cur: cur=e; g=gg; ok=True; break
            if not ok: st/=2
        if cur<best[0]: best=(cur,g)
    return best
e0,g0=refine(Z,G[b]); tot=(abs(Z)**2).sum()
from astropy.time import Time
gm=Time(tc,format='gps').sidereal_time('mean','greenwich').radian; s=-g0; ra=(math.atan2(s[1],s[0])+gm)%(2*math.pi); dec=math.asin(s[2]); print('SKY source at RA %.1f deg Dec %.1f deg; delays to the centre (ms): '%(math.degrees(ra),math.degrees(dec)),{k:round(1e3*float(p@g0/c),2) for k,p in zip(ifo,pos)})
# region allowed by the residual (difference below the 90 per cent point for 2 parameters)
nrm=np.mean([(abs(W(t0+dt)[k])**2).mean() for dt in (-60,-50,-40,-30,-20,20,30,40,50,60) for k in range(3)]); print('NORM noise power per bin',nrm)
ok=E-e0<2.303; print('SKY area with residual within the 90 per cent region: %.0f square degrees'%(ok.mean()*41253))
ra0,dec0=math.radians(47.75),math.radians(-44.95); lon=ra0-gm; gp=-np.array([math.cos(dec0)*math.cos(lon),math.cos(dec0)*math.sin(lon),math.sin(dec0)]); ep=(abs(project(gp,Z)[2])**2).sum(); print('SKY published direction: residual %.1f against the smallest %.1f; angle between the two %.0f deg; delays (ms) '%(ep,e0,math.degrees(math.acos(gp@g0))),{k:round(1e3*float(p@gp/c),2) for k,p in zip(ifo,pos)},'number of independent complex samples %.0f'%(nrm*band.sum()))
g0=gp; e0=ep
# background: residual energy for pure noise at the same direction and with a free direction
bg=[]; bgf=[]; bgt=[]
for q in range(1,401):
    t=tc+(q+1)*2.*(1 if q%2 else -1)
    zz=W(t); 
    if not np.isfinite(zz).all(): continue
    bg.append((abs(project(g0,zz)[2])**2).sum()); bgt.append((abs(zz)**2).sum())
bg=np.array(bg); bgt=np.array(bgt); print('NULL energy: event %.1f; noise at the same direction mean %.1f sd %.1f, share of noise windows above the event %.2f  | total energy event %.1f, noise %.1f sd %.1f'%(e0,bg.mean(),bg.std(),(bg>e0).mean(),tot,bgt.mean(),bgt.std()))
# wrong speed or wrong delay: residual if the wave does not travel with c
for v in (.5,.7,.8,.9,1.,1.1,1.25,1.5,2.,1e9): 
    d=Z*np.exp(2j*np.pi*fb[None]*(pos@g0)[:,None]/c/v); A,V,w=frame(g0); M=np.einsum('kaf,kbf->fab',A,A); h=np.einsum('fab,fb->fa',np.linalg.inv(M),np.einsum('kaf,kf->fa',A,d)); print('SPEED %.3g c, direction fixed: residual %.1f'%(v,(abs(d-np.einsum('kaf,fa->kf',A,h))**2).sum()))
# polarizations as a function of time (seconds at the centre of the earth), strain units
Zl=np.array([seg(k,tc)[band] for k in ifo]); h,Mi,res,d,V,w=project(g0,Zl); full=np.zeros((2,len(fr)),complex); 
for a in range(2): full[a,band]=h[:,a]
scale=ref*math.sqrt(Tn/2)          # undo the normalisation of the whitening
ht=np.array([np.fft.irfft(f*fs*scale,n) for f in full]); off=(abs(u)>.5)&(abs(u)<1.4); sd=ht[:,off].std(1); mm=abs(u)<.1
pred=[math.sqrt((Mi[:,a,a]).sum()*df)*ref for a in range(2)]
print('STRAIN dominant polarization: peak %.2e, error (measured from noise) %.2e, from the spectra %.2e, ratio %.1f'%(abs(ht[0][mm]).max(),sd[0],pred[0],abs(ht[0][mm]).max()/sd[0])); print('STRAIN second polarization: peak %.2e, error %.2e, from the spectra %.2e; eigenvalue ratio %.3f'%(abs(ht[1][mm]).max(),sd[1],pred[1],w[1]/w[0]))
import zlib,base64
def dump(nm,a): a=np.asarray(a,np.float32); print('ARR',ev+'_'+nm,'x'.join(map(str,a.shape)),base64.b64encode(zlib.compress(a.tobytes(),9)).decode())
sel=(u>-.2)&(u<.12); dump('u',u[sel]); dump('h',ht[:,sel]*1e21); dump('sd',sd*1e21); dump('det',np.array([(np.fft.irfft(np.where(band,1,0)*Zc_*np.sqrt(P[k]*Tn/2)*fs,n))[sel]*1e21 for k,Zc_ in ((k,seg(k,tc)) for k in ifo)])); dump('g',g0); dump('nullbg',bg)
hh=np.zeros(len(fr),complex); 
r=[]
for i in range(3): z_=np.zeros(len(fr),complex); z_[band]=res[i]; r.append(np.fft.irfft(z_,n)[sel]*np.sqrt(n))
dump('res',r)
