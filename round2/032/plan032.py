#!/usr/bin/env python3
"""032: rounds driver (plan / merge / final) for enum032 (see README.md).

state/: pool.txt (verified feasible vectors 'E T cost err' + witness), prefixes.txt (pending prefixes 'n t1..tn'),
        open.txt (pending multisets 'lb ub t1..t10'), done_prefixes.txt, round.txt

  plan032.py init  state/ in.txt NSH               -> all pairs pending; MATRIX
  plan032.py merge state/ results/ in.txt NSH ROOT -> verify witnesses (author's build/verify), fold results; MATRIX
  plan032.py final state/ in.txt                          -> exit 0 iff no prefix and no open multiset is pending
"""
import sys, os, json, glob
def nondom(V):
    V = sorted(set(V))
    return [v for v in V if not any(u != v and all(a <= b for a, b in zip(u, v)) for u in V)]
def read_lines(fn): return [l.split() for l in open(fn)] if os.path.exists(fn) else []
def matrix(st, nsh):
    npre = len(read_lines(os.path.join(st, 'prefixes.txt'))); nop = len(read_lines(os.path.join(st, 'open.txt')))
    m = list(range(min(nsh, max(npre, nop)))) if (npre or nop) else []
    open(os.path.join(st, 'nsh.txt'), 'w').write(str(max(len(m), 1)))
    print('pending prefixes', npre, 'pending open multisets', nop); print('MATRIX=' + json.dumps(m))
def init(st, inp, nsh):
    os.makedirs(st, exist_ok=True)
    nt = int(open(inp).readline())
    with open(os.path.join(st, 'prefixes.txt'), 'w') as f:
        for a in range(nt):
            for b in range(a, nt): f.write('2 %d %d\n' % (a, b))
    for fn in ('open.txt', 'pool.txt', 'done_prefixes.txt'): open(os.path.join(st, fn), 'w').close()
    matrix(st, nsh)
def verifier(root, inp):
    sys.path.insert(0, root + '/code')
    from scheduler import load, build, result, verify
    from integer_certificate import scaled
    d = scaled(load(root + '/data/instance.json'))
    order = json.load(open(inp + '.types.json'))['order']
    tj = json.load(open(inp + '.names.json'))
    def check(vec, sel, starts):
        ch = [x for t in sel for x in order[t]]
        b = build(d, ch)
        if b is None: return False
        ops = b[0]; s = {}; k = 0
        for c, t in enumerate(sel):
            for nm in tj[t]:
                key = ('%02d_%s->%02d_%s' % (c, nm.split('->')[0], c, nm.split('->')[1])) if '->' in nm else '%02d_%s' % (c, nm)
                s[key] = starts[k]; k += 1
        if set(s) != set(ops) or k != len(starts): return False
        T = max(s[v] + ops[v][1] for v in ops)
        row = result(d, ch, b, (T, s))
        if not verify(d, row): pass          # verify() returns T <= deadline; feasibility failures raise
        return (row['E_mJ'], row['T_ms'], row['cost'], row['error']) == tuple(vec)
    return check
def merge(st, rd, inp, nsh, root):
    check = verifier(root, inp)
    pool = {}
    for l in open(os.path.join(st, 'pool.txt')):
        p = l.split('|'); pool[tuple(map(int, p[0].split()))] = l.strip()
    bad = 0; newv = 0
    for fn in glob.glob(os.path.join(rd, '**', '*.pool'), recursive=True):
        for l in open(fn):
            if '|' not in l: continue
            v, sel, s = l.split('|'); v = tuple(map(int, v.split())); sel = list(map(int, sel.split())); s = list(map(int, s.split()))
            if v in pool: continue
            try: ok = check(v, sel, s)
            except AssertionError: ok = False
            if ok: pool[v] = l.strip(); newv += 1
            else: bad += 1; print('REJECTED witness', l[:120])
    keep = set(nondom(list(pool)))
    with open(os.path.join(st, 'pool.txt'), 'w') as f:
        for v in sorted(keep): f.write(pool[v] + '\n')
    # prefixes: DONE / UNFINISHED from .stat; unfinished ones are expanded by one more type
    done = set(tuple(l) for l in read_lines(os.path.join(st, 'done_prefixes.txt')))
    unfinished = []
    for fn in glob.glob(os.path.join(rd, '**', '*.stat'), recursive=True):
        for l in open(fn):
            w = l.split()
            if w and w[0] == 'DONE': done.add(tuple(w[1:]))
            elif w and w[0] == 'UNFINISHED': unfinished.append(tuple(w[1:]))
    pend = [tuple(l) for l in read_lines(os.path.join(st, 'prefixes.txt'))]
    nt = int(open(inp).readline()); newp = []
    started = set(unfinished)
    for p in pend:
        if p in done: continue
        if p not in started: newp.append(p); continue          # not started (or shard lost): keep as is
        pre = list(map(int, p[1:]))
        if len(pre) >= 9: newp.append(p); continue
        for t in range(pre[-1], nt): newp.append(tuple(map(str, [len(pre) + 1] + pre + [t])))
    with open(os.path.join(st, 'prefixes.txt'), 'w') as f:
        for p in newp: f.write(' '.join(p) + '\n')
    with open(os.path.join(st, 'done_prefixes.txt'), 'w') as f:
        for p in sorted(done): f.write(' '.join(p) + '\n')
    # open multisets: union of shard outputs (those already resolved are not re-emitted by exact shards)
    op = set()
    exact_ran = bool(glob.glob(os.path.join(rd, '**', 'x*.open'), recursive=True))
    if not exact_ran: op |= set(tuple(l) for l in read_lines(os.path.join(st, 'open.txt')))
    else:      # a shard that failed or was lost has no x<shard>.open: its open multisets stay pending
        old = int(open(os.path.join(st, 'nsh.txt')).read())
        ran = set(os.path.basename(fn)[1:-5] for fn in glob.glob(os.path.join(rd, '**', 'x*.open'), recursive=True))
        op |= set(tuple(l) for i, l in enumerate(read_lines(os.path.join(st, 'open.txt'))) if str(i % old) not in ran)
    for fn in glob.glob(os.path.join(rd, '**', '*.open'), recursive=True):
        for l in open(fn):
            if l.strip(): op.add(tuple(l.split()))
    with open(os.path.join(st, 'open.txt'), 'w') as f:
        for o in sorted(op): f.write(' '.join(o) + '\n')
    print('pool vectors (nondominated, verified):', len(keep), 'new', newv, 'rejected', bad)
    matrix(st, nsh)
    return bad
def final(st, inp):
    lines = open(inp).read().split('\n'); nt = int(lines[0]); na = int(lines[1 + nt])
    arch = [tuple(map(int, lines[2 + nt + i].split())) for i in range(na)]
    pre = read_lines(os.path.join(st, 'prefixes.txt')); op = read_lines(os.path.join(st, 'open.txt'))
    pool = [tuple(map(int, l.split('|')[0].split())) for l in open(os.path.join(st, 'pool.txt'))]
    front = nondom(pool + arch)
    out = dict(pending_prefixes=len(pre), open_multisets=len(op), frontier_size=len(front), frontier=front,
               certified=not pre and not op)
    json.dump(out, open(os.path.join(st, 'final032.json'), 'w'))
    print(json.dumps({k: v for k, v in out.items() if k != 'frontier'}))
    print('CERTIFIED' if out['certified'] else 'NOT CERTIFIED'); return 0 if out['certified'] else 1
if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'init': init(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    elif c == 'merge': sys.exit(1 if merge(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]) else 0)
    elif c == 'final': sys.exit(final(sys.argv[2], sys.argv[3]))
