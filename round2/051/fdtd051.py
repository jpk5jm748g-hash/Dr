"""051: resolution study of the archived open-flux Meep benchmark (logs/r12/github/open_flux/open_flux.py).
Geometry, source, monitors and run logic are the author's, unchanged; only the resolution (and the larger
PML/clearance/run-time configuration (.85, .55, 85) of the author's last row) is a parameter.
NUMERICAL EVIDENCE, NOT A PROOF.   usage: python fdtd051.py <resolution> [pml clearance after]"""
import json, math, sys, time, meep as mp
w,l,h,t,n=.5,1.25,.25,.125,3.
f0=1.
def run(res,pml,clearance,after):
    full=(w,l,h+2*t)
    cell=mp.Vector3(*(a+2*(clearance+pml) for a in full))
    geo=[mp.Block(size=mp.Vector3(w,l,h),material=mp.Medium(index=n))]
    for s in [-1,1]:
        geo.append(mp.Block(center=mp.Vector3(0,0,s*(h+t)/2),size=mp.Vector3(w,l,t),material=mp.metal))
    src=mp.Source(mp.GaussianSource(f0,fwidth=.6),component=mp.Ez,center=mp.Vector3(.06,.13,0))
    sim=mp.Simulation(cell_size=cell,geometry=geo,boundary_layers=[mp.PML(pml)],sources=[src],resolution=res,dimensions=3)
    def box(gap):
        dims=[a+2*gap for a in full]
        mon=[]
        for axis in range(3):
            for sign in [-1,1]:
                center=[0.,0.,0.];center[axis]=sign*dims[axis]/2
                size=dims[:];size[axis]=0.
                mon.append((sign,sim.add_flux(f0,.30,5,mp.FluxRegion(center=mp.Vector3(*center),size=mp.Vector3(*size),direction=(mp.X,mp.Y,mp.Z)[axis]))))
        return mon
    a,b=box(.13),box(.27)
    t0=time.time(); sim.run(until_after_sources=after)
    def get(mon):
        faces=[[s*x for x in mp.get_fluxes(m)] for s,m in mon]
        return [sum(v) for v in zip(*faces)],faces
    aa,fa=get(a);bb,fb=get(b)
    freq=mp.get_flux_freqs(a[0][1])
    err=[abs(x-y)/max(abs(x),abs(y),1e-30) for x,y in zip(aa,bb)]
    sim.reset_meep()
    return dict(resolution=res,pml=pml,clearance=clearance,after=after,frequency=freq,inner=aa,outer=bb,inner_faces=fa,outer_faces=fb,
                relative_shell_flux_error=err,seconds=time.time()-t0)
if __name__=='__main__':
    res=int(sys.argv[1]); pml,clr,after=(float(x) for x in sys.argv[2:5]) if len(sys.argv)>4 else (.85,.55,85.)
    row=run(res,pml,clr,after)
    out=dict(item='051',label='numerical evidence, not a proof',scope='generic open lossless PEC plate radiator, not QCL',meep=mp.__version__,row=row)
    json.dump(out,open('fdtd051_res%d.json'%res,'w'),indent=1)
    print(json.dumps(out,indent=1))
