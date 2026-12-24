#!/usr/bin/env python3
"""Tiny local test: two synthetic passive 4-port lines (ports 1,2 -> 3,4) in a zip."""
import zipfile,numpy as np,sys
def line(fs,loss_db_per_ghz):
    out=['# GHZ S RI R 50']
    for f in fs:
        g=10**(-loss_db_per_ghz*f/20)*np.exp(-1j*2*np.pi*f*0.05);S=np.zeros((4,4),complex)
        S[2,0]=S[0,2]=S[3,1]=S[1,3]=g
        out.append(' '.join('%.12e'%x for x in [f]+[v for z in S.flatten() for v in (z.real,z.imag)]))
    return '\n'.join(out)+'\n'
with zipfile.ZipFile(sys.argv[1],'w') as z:
    z.writestr('a_thru.s4p',line(np.linspace(0.01,60,600),0.5));z.writestr('b_thru.s4p',line(np.linspace(0.01,100,1000),0.8))
