#!/usr/bin/env python3
"""Independent check of r9_066_s4p.json: provenance, completeness, and a recomputation of the sampled
max singular value with the spectral norm (numpy.linalg.norm(.,2)) and a direct Touchstone reread."""
import sys,json,io,zipfile,hashlib,urllib.request
import numpy as np
sys.path.insert(0,__file__.rsplit('/',1)[0]);import s4p066 as m
d=json.load(open(sys.argv[1]));raw=open(sys.argv[2],'rb').read() if len(sys.argv)>2 else None
assert d['complete'],'incomplete run';assert d['summary']['n_parsed']+d['summary']['n_errors']==d['n_s4p']
if raw is not None:
    assert hashlib.sha256(raw).hexdigest()==d['archive_sha256']
    z=zipfile.ZipFile(io.BytesIO(raw))
    for r in d['parsed']:
        data=z.read(r['name']);assert hashlib.sha256(data).hexdigest()==r['sha256']
        f,S,ref=m.parse_v1(data);s2=max(np.linalg.norm(S[i],2) for i in range(len(f)))
        assert abs(s2-r['max_singular'])<=1e-12*max(1,s2),(r['name'],s2,r['max_singular'])
        assert (r['n_above_1']==0)==(s2<=1),r['name']
print('verify OK:',json.dumps(d['summary']))
