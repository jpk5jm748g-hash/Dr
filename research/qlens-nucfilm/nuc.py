"""Film of the relative motion of protons and neutrons in lead-208 from measured photoabsorption (EXFOR L0021011, Veyssiere et al. 1970)."""
import urllib.request,re,numpy as np,math
t=urllib.request.urlopen('https://raw.githubusercontent.com/IAEA-NDS/exfor_master/main/exforall/L00/L0021.x4',timeout=60).read().decode('latin1')
s=[q for q in re.split(r'(?=^SUBENT)',t,flags=re.M) if q.startswith('SUBENT        L0021011')][0]; d=[]
for l in s[s.index('DATA-ERR'):].splitlines()[2:]:
    if l.startswith('ENDDATA'): break
    d.append([float(x) for x in l[:33].split()])
E,S,e=np.array(d).T; hc=197.3269804; al=1/137.035999; Z,N,A=82,126,208
w=np.zeros(len(E)); w[1:]+=np.diff(E)/2; w[:-1]+=np.diff(E)/2
print('DATA',len(E),E[0],E[-1],'peak',S.max(),'at',E[S.argmax()])
f=.1    # mb -> fm^2
trk=(w*S).sum(); print('CHECK integral of sigma %.0f MeV mb, 60NZ/A = %.0f, ratio %.3f'%(trk,60*N*Z/A,trk/(60*N*Z/A)))
aD=hc/(2*math.pi**2)*(w*S*f/E**2).sum(); eaD=hc/(2*math.pi**2)*(w*e*f/E**2).sum(); print('CHECK dipole polarizability %.2f +- %.2f fm^3 (errors added linearly)'%(aD,eaD))
c=w*f/(4*math.pi**2*al*E)/(N*Z/A)**2; C0=(c*S).sum(); B=(c*e).sum(); print('FILM C(0) of the distance along one axis %.4e fm^2, rms %.4f fm, bound %.2f %%'%(C0,C0**.5,100*B/C0))
E0=(c*S*E).sum()/C0; print('FILM mean energy %.2f MeV, period %.1f fm/c'%(E0,2*math.pi*hc/E0)); T=np.linspace(0,600,601); F=np.array([(c*S*np.exp(-1j*E*x/hc)).sum() for x in T])/C0
print('FILM value at 0,25,50,... fm/c:',' '.join('%.3f'%v for v in F.real[::25])); z=np.where(F.real[:-1]*F.real[1:]<0)[0]; print('FILM zeros',z[:8]); print('FILM modulus falls to 1/e at',T[np.argmax(abs(F)<math.exp(-1))],'fm/c'); print('FILM share above 25 MeV %.3f'%((c*S)[E>25].sum()/C0))
o=np.arange(0,len(E),2); w2=np.zeros(len(o)); w2[1:]+=np.diff(E[o])/2; w2[:-1]+=np.diff(E[o])/2; print('FILM every second point: C(0) changes by %.2f %%'%(100*((w2*S[o]/E[o]).sum()/(w*S/E).sum()-1)))
for a in range(0,len(E)): print('PT %.3f %.2f %.2f'%(E[a],S[a],e[a]))
