"""051 sharded: the part-1 resolution study (round2/051/fdtd051.py: the author's archived open-flux benchmark,
geometry/source/monitors unchanged) as a CHAIN of short jobs per resolution.  Each job runs until its wall-clock
budget, then dumps the time-domain fields (sim.dump) and every flux monitor's accumulated DFT data
(get_flux_data, one file per MPI rank) into a checkpoint directory; the next job of the chain rebuilds the identical
simulation, loads both, checks that the restored Meep time equals the saved time, and continues.
NUMERICAL EVIDENCE, NOT A PROOF.

usage (under mpirun or alone):  python fdtd051c.py <resolution> <budget_seconds> <ckpt_dir> [pml clearance after]
writes <ckpt_dir>/status.json  {finished, meep_time, T_end, chunks}; when finished also fdtd051_res<r>.json
(same format as part 1, so round2/051/verify.py applies unchanged)."""
import json, os, sys, time, pickle
import numpy as np
import meep as mp
w, l, h, t, n = .5, 1.25, .25, .125, 3.
f0 = 1.


def build(res, pml, clearance):
    full = (w, l, h + 2 * t)
    cell = mp.Vector3(*(a + 2 * (clearance + pml) for a in full))
    geo = [mp.Block(size=mp.Vector3(w, l, h), material=mp.Medium(index=n))]
    for s in [-1, 1]:
        geo.append(mp.Block(center=mp.Vector3(0, 0, s * (h + t) / 2), size=mp.Vector3(w, l, t), material=mp.metal))
    src = mp.Source(mp.GaussianSource(f0, fwidth=.6), component=mp.Ez, center=mp.Vector3(.06, .13, 0))
    sim = mp.Simulation(cell_size=cell, geometry=geo, boundary_layers=[mp.PML(pml)], sources=[src], resolution=res, dimensions=3)

    def box(gap):
        dims = [a + 2 * gap for a in full]; mon = []
        for axis in range(3):
            for sign in [-1, 1]:
                center = [0., 0., 0.]; center[axis] = sign * dims[axis] / 2
                size = dims[:]; size[axis] = 0.
                mon.append((sign, sim.add_flux(f0, .30, 5, mp.FluxRegion(center=mp.Vector3(*center), size=mp.Vector3(*size),
                                                                             direction=(mp.X, mp.Y, mp.Z)[axis]))))
        return mon
    a, b = box(.13), box(.27)
    return sim, a, b


def allmax(x):
    """max over MPI ranks (every rank must take the same break decision)."""
    if hasattr(mp, 'max_to_all'):
        return mp.max_to_all(float(x))
    try:
        from mpi4py import MPI
        return MPI.COMM_WORLD.allreduce(float(x), op=MPI.MAX)
    except ImportError:
        assert mp.count_processors() == 1, 'need meep.max_to_all or mpi4py under MPI'
        return float(x)


def main():
    res = int(sys.argv[1]); budget = float(sys.argv[2]); ck = sys.argv[3]
    pml, clr, after = (float(x) for x in sys.argv[4:7]) if len(sys.argv) > 6 else (.85, .55, 85.)
    os.makedirs(ck, exist_ok=True); t0 = time.time(); stf = os.path.join(ck, 'status.json')
    st = json.load(open(stf)) if os.path.exists(stf) else dict(finished=False, meep_time=0.0, chunks=0, wall=0.0)
    if st['finished']:
        if mp.am_master(): print('already finished at t =', st['meep_time'])
        return
    sim, A, B = build(res, pml, clr); mons = [m for _, m in A + B]
    resumed = st['chunks'] > 0
    if resumed:
        sim.load(os.path.join(ck, 'fields'), load_structure=False, load_fields=True)
    sim.init_sim()
    if resumed:
        tt = sim.meep_time()
        if abs(tt - st['meep_time']) > 1e-9 * max(1, tt):
            raise SystemExit('restored Meep time %r != saved %r: checkpoint not usable' % (tt, st['meep_time']))
        with open(os.path.join(ck, 'flux_rank%d.pkl' % mp.my_rank()), 'rb') as f: data = pickle.load(f)
        assert len(data) == len(mons)
        for m, d in zip(mons, data): sim.load_flux_data(m, d)
    T_end = sim.fields.last_source_time() + after
    if mp.am_master(): print('res %d: start t=%.4f T_end=%.4f chunk %d' % (res, sim.meep_time(), T_end, st['chunks'] + 1), flush=True)
    margin = 90.0
    while sim.meep_time() < T_end - 1e-12:
        if allmax(time.time() - t0) > budget - margin: break      # collective decision: all ranks stop together
        sim.run(until=min(1.0, T_end - sim.meep_time()))
    st['meep_time'] = sim.meep_time(); st['T_end'] = T_end; st['chunks'] += 1; st['wall'] += time.time() - t0
    if sim.meep_time() >= T_end - 1e-12:
        def get(mon):
            faces = [[s * x for x in mp.get_fluxes(m)] for s, m in mon]
            return [sum(v) for v in zip(*faces)], faces
        aa, fa = get(A); bb, fb = get(B); freq = mp.get_flux_freqs(A[0][1])
        err = [abs(x - y) / max(abs(x), abs(y), 1e-30) for x, y in zip(aa, bb)]
        st['finished'] = True
        if mp.am_master():
            row = dict(resolution=res, pml=pml, clearance=clr, after=after, frequency=freq, inner=aa, outer=bb, inner_faces=fa,
                       outer_faces=fb, relative_shell_flux_error=err, seconds=st['wall'], chunks=st['chunks'],
                       mpi_ranks=mp.count_processors())
            out = dict(item='051', label='numerical evidence, not a proof', scope='generic open lossless PEC plate radiator, not QCL',
                       meep=mp.__version__, row=row)
            json.dump(out, open(os.path.join(ck, 'fdtd051_res%d.json' % res), 'w'), indent=1)
            print(json.dumps(out, indent=1))
    else:
        sim.dump(os.path.join(ck, 'fields'), dump_structure=False, dump_fields=True)
        data = [sim.get_flux_data(m) for m in mons]
        with open(os.path.join(ck, 'flux_rank%d.pkl' % mp.my_rank()), 'wb') as f: pickle.dump(data, f)
        if mp.am_master(): print('checkpoint at t=%.4f of %.4f (%.1f%%)' % (sim.meep_time(), T_end, 100 * sim.meep_time() / T_end), flush=True)
    if mp.am_master(): json.dump(st, open(stf, 'w'), indent=1)


if __name__ == '__main__':
    main()
