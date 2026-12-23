#!/usr/bin/env python3
"""117: plan / run / merge driver for the first-order certified quadrature q117t (see README.md).

Pieces: (K, s, part, nv, j) = E-slab s of K (K a power of two) x v-piece j of nv, part ev (x = q d in [0,4]) or prop
(u in [0,1]).  A piece that does not finish in time is split into 4 children (2K, 2s+a) x (2nv, 2j+b) next round.

  run117.py init  K NSHARDS state/            -> state/pending.json, prints MATRIX=[...]
  run117.py plan  state/ NSHARDS             -> (re)assign pending pieces to shards, prints MATRIX=[...]
  run117.py run   state/pending.json SHARD BIN TAU BUDGET_S out.jsonl   (parallel over all cores)
  run117.py merge state/ results_dir         -> folds results into state/done.jsonl, writes new pending.json
  run117.py final state/ WIDTH_MAX           -> exact coverage + exact sum of the enclosures; exit 0 iff certified
"""
import sys, os, json, glob, time, subprocess
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor

def key(p): return (p['K'], p['s'], p['part'], p['nv'], p['j'])

def save_pending(st, pend, nsh):
    for i, p in enumerate(pend): p['shard'] = i % nsh
    json.dump(pend, open(os.path.join(st, 'pending.json'), 'w'))
    shards = sorted({p['shard'] for p in pend})
    print('pending pieces', len(pend)); print('MATRIX=' + json.dumps(shards))

def init(K, nsh, st):
    os.makedirs(st, exist_ok=True)
    pend = [dict(K=K, s=s, part=part, nv=1, j=0) for part in ('ev', 'prop') for s in range(K)]
    open(os.path.join(st, 'done.jsonl'), 'w').close()
    save_pending(st, pend, nsh)

def run(pfile, shard, binary, tau, budget, out):
    t0 = time.time()
    pend = [p for p in json.load(open(pfile)) if p['shard'] == shard]
    # heaviest first: ev pieces at large E
    pend.sort(key=lambda p: (p['part'] != 'ev', -(p['s'] + 0.5) / p['K']))
    ncpu = os.cpu_count() or 2
    def one(p):
        left = budget - (time.time() - t0)
        if left < 5: return dict(p, timeout=1, failed=0, skipped=1)
        dl = min(left - 2, float(os.environ.get('PIECE_MAX_S', '420')))
        r = subprocess.run([binary, str(p['K']), str(p['s']), p['part'], str(tau), str(dl), str(p['nv']), str(p['j'])],
                           capture_output=True, text=True)
        try: res = json.loads(r.stdout.strip().splitlines()[-1])
        except Exception: res = dict(failed=1, timeout=0, err=r.stderr[-500:])
        res.update({k: p[k] for k in ('K', 's', 'part', 'nv', 'j')}); res['rc'] = r.returncode
        return res
    with ThreadPoolExecutor(ncpu) as ex: res = list(ex.map(one, pend))
    with open(out, 'w') as f:
        for r in res: f.write(json.dumps(r) + '\n')
    ok = sum(1 for r in res if r.get('rc') == 0)
    print(f'shard {shard}: {ok}/{len(res)} pieces finished, cpus {ncpu}, {time.time() - t0:.0f} s')

def merge(st, rdir):
    pend = json.load(open(os.path.join(st, 'pending.json')))
    got = {}
    for fn in glob.glob(os.path.join(rdir, '**', '*.jsonl'), recursive=True):
        for line in open(fn):
            if line.strip():
                r = json.loads(line); got[key(r)] = r
    newp = []; ndone = 0
    with open(os.path.join(st, 'done.jsonl'), 'a') as f:
        for p in pend:
            r = got.get(key(p))
            if r and r.get('rc') == 0 and not r.get('failed') and not r.get('timeout'):
                f.write(json.dumps(r) + '\n'); ndone += 1
            elif r and r.get('failed'):
                print('FAILED piece (depth limit or error):', json.dumps(r)); newp.append(dict(p, hard_fail=1))
            else:
                for a in (0, 1):
                    for b in (0, 1):
                        newp.append(dict(K=2 * p['K'], s=2 * p['s'] + a, part=p['part'], nv=2 * p['nv'], j=2 * p['j'] + b))
    print(f'merged: {ndone} finished, {len(newp)} pieces pending')
    return newp

def final(st, wmax):
    done = [json.loads(l) for l in open(os.path.join(st, 'done.jsonl')) if l.strip()]
    pend = json.load(open(os.path.join(st, 'pending.json'))) if os.path.exists(os.path.join(st, 'pending.json')) else []
    ok = True
    if pend: print('NOT CERTIFIED: pending pieces remain:', len(pend)); ok = False
    for part in ('ev', 'prop'):
        P = [r for r in done if r['part'] == part]
        # dyadic rectangles [s/K,(s+1)/K] x [j/nv,(j+1)/nv] in index space: total area 1 and pairwise disjoint => partition
        area = sum(F(1, r['K'] * r['nv']) for r in P)
        Lk = max(r['K'] for r in P); Lv = max(r['nv'] for r in P)
        R = sorted(((r['s'] * (Lk // r['K']), (r['s'] + 1) * (Lk // r['K']), r['j'] * (Lv // r['nv']), (r['j'] + 1) * (Lv // r['nv']))
                    for r in P))
        disjoint = len(set(R)) == len(R)
        for i, (a0, a1, b0, b1) in enumerate(R):          # exact pairwise check in integer index space
            for (c0, c1, d0, d1) in R[i + 1:]:
                if c0 >= a1: break
                if d0 < b1 and b0 < d1: disjoint = False
        print(f'{part}: {len(P)} pieces, index-area {area}, disjoint {disjoint}')
        if area != 1 or not disjoint: ok = False
        # E endpoints of every piece are (s*EG)/K computed in binary64; check they are what q117t integrated
        for r in P:
            if r['E0'] != (r['s'] * 0.36) / r['K'] or r['E1'] != ((r['s'] + 1) * 0.36) / r['K']: ok = False; print('endpoint mismatch', r)
    lo = sum(F(r['lo']) for r in done); hi = sum(F(r['hi']) for r in done)
    tail = F(1, 10**60)          # tail117.py with X = 4: omitted q d > 4 heat < 10^-63.7 W/m^2
    hi += tail
    flo, fhi = float(lo), float(hi)
    if F(flo) > lo: flo = __import__('math').nextafter(flo, -1e308)
    if F(fhi) < hi: fhi = __import__('math').nextafter(fhi, 1e308)
    width = fhi - flo
    arch = {'n160': 8420.979560469994, 'n320': 8195.63905993122, 'n640': 8422.707606184758, 'n960': 8400.924125591979}
    out = dict(certified_enclosure_W_per_m2=[flo, fhi], width=width, pieces=len(done), boxes=sum(r['boxes'] for r in done),
               archived_quadrature_values={k: dict(value=v, inside=flo <= v <= fhi) for k, v in arch.items()},
               coverage_ok=ok, width_max=wmax)
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(st, 'final117.json'), 'w'), indent=1)
    cert = ok and width <= wmax
    print('CERTIFIED' if cert else 'NOT CERTIFIED')
    return 0 if cert else 1

if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'init': init(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif c == 'run': run(sys.argv[2], int(sys.argv[3]), sys.argv[4], float(sys.argv[5]), float(sys.argv[6]), sys.argv[7])
    elif c == 'merge':
        newp = merge(sys.argv[2], sys.argv[3]); save_pending(sys.argv[2], newp, int(sys.argv[4]) if len(sys.argv) > 4 else 256)
    elif c == 'final': sys.exit(final(sys.argv[2], float(sys.argv[3])))
