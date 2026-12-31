"""Look for public photoabsorption data of lead-208 (EXFOR / IAEA photonuclear library)."""
import urllib.request,re
def get(u):
    try: r=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=40); b=r.read(); return b
    except Exception as e: return ('ERR '+str(e)).encode()
for u in ['https://www-nds.iaea.org/public/download-endf/IAEA-PD-2019/','https://www-nds.iaea.org/public/download-endf/IAEA-PD-2019/g/','https://nds.iaea.org/exfor/servlet/X4sGetSubent?subID=L0021006&plus=2','https://nds.iaea.org/exfor/servlet/X4sGetSubent?subID=L0021012&plus=2','https://www-nds.iaea.org/exfor/x4get?sub=L0021006&op=csv','https://nds.iaea.org/dataexplorer/api/reactions/xs?target_elem=Pb&target_mass=208&inc_pt=G&reaction=g%2Cabs&table=True','https://nds.iaea.org/dataexplorer/api/reactions/xs?target_elem=Pb&target_mass=208&inc_pt=G&reaction=g%2Cx&table=True','https://raw.githubusercontent.com/IAEA-NDS/exfor_master/main/README.md','https://api.github.com/repos/IAEA-NDS/exfor_master/contents/exforall/L00','https://raw.githubusercontent.com/IAEA-NDS/exfor_master/main/exforall/L00/L0021.x4']:
    b=get(u); t=b.decode('latin1'); print('URL',u,len(b)); print('\n'.join(l for l in t.splitlines()[:25])[:1800]); 
    if '8237' in t or 'Pb-208' in t: print('HIT',re.findall(r'[^"\s<>]*(?:8237|Pb-208)[^"\s<>]*',t)[:6])
