import urllib.request,re
def get(u):
    try: r=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=60); return r.read().decode('latin1')
    except Exception as e: return 'ERR '+repr(e)
for u in ['https://gwosc.org/eventapi/json/GWTC-1-confident/GW170814/v3/','https://gwosc.org/eventapi/json/allevents/','https://gwosc.org/api/v2/events/GW170814','https://gwosc.org/api/v2/event-versions/GW170814-v3/strain-files','https://gwosc.org/archive/links/O2_4KHZ_R1/H1/1186741000/1186742000/json/']:
    t=get(u); print('URL',u,len(t)); print(t[:1500].replace('\n',' '))
for i in ('L0021','L0002','L0028','L0137','M0040','M0636','M0720'):
    t=get(f'https://raw.githubusercontent.com/IAEA-NDS/exfor_master/main/exforall/{i[:3]}/{i}.x4'); print('ENTRY',i,len(t))
    for s in re.split(r'(?=^SUBENT)',t,flags=re.M):
        if '82-PB-208' in s: print('SUB|'+'\nSUB|'.join(l.rstrip()[:66] for l in s.splitlines()[:140]))
    if i=='L0021': print('HEAD|'+'\nHEAD|'.join(l[:66] for l in t.splitlines()[:40]))
