"""Download the compilation of R = sigma(e+e- -> hadrons)/sigma(mu mu) of the Particle Data Group; print it into the log."""
import urllib.request,sys
for y in range(2025,2012,-1):
    for host in('https://pdg.lbl.gov','https://pdg.web.cern.ch'):
        for n in(f'rpp{y}-hadronicrpp_page1001.dat',f'hadronicrpp_page1001.dat',f'rpp{y}-sigma_R_ee.dat',f'rpp{y}-sigma_R_ee.txt'):
            u=f'{host}/{y}/hadronic-xsections/{n}'
            try: t=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=20).read().decode('latin1')
            except Exception as e: continue
            if '<html' in t[:500].lower(): continue
            print('FOUND',u,len(t)); open('R.dat','w').write(t); L=t.splitlines(); print('LINES',len(L))
            for l in L: print('D|'+l)
            sys.exit()
print('nothing')
