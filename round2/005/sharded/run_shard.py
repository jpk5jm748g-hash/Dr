#!/usr/bin/env python3
"""005 sharded: run the arcs of one shard.  usage: run_shard.py <plan.json> <shard_index> <total_seconds> <outdir>
Each arc gets an equal share of the time budget; q30s.py stops cleanly at its deadline and records s_reached."""
import sys, json, os, subprocess, time
here = os.path.dirname(os.path.abspath(__file__))
plan, idx, budget, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), os.path.abspath(sys.argv[4])
arcs = json.load(open(plan))['shards'][idx]; os.makedirs(out, exist_ok=True); t0 = time.time()
for k, a in enumerate(arcs):
    left = budget - (time.time() - t0); share = left / (len(arcs) - k)
    name = os.path.join(out, 'q30s_sc%s_r%s_e%d_%s_%s.json' % (a.get('sc', '21/20').replace('/', '_'), a['r'], a['edge'], a['sa'], a['sb']))
    env = dict(os.environ, DEADLINE=str(max(30.0, share)), OUTJSON=name, EIG_MUST_EXIST='1', LAMSTAR=a.get('lamstar', ''))
    print('== arc', a, 'deadline %.0fs' % share, flush=True)
    subprocess.run([sys.executable, os.path.join(here, 'q30s.py'), a.get('sc', '21/20'), '1/30', a['r'], str(a['edge']), a['sa'], a['sb']],
                   env=env, cwd=out)
