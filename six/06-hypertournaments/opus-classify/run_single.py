#!/usr/bin/env python3
"""Search one-point non-AP certificates for Forb(F), F a single t-vertex n-type.
usage: run_single.py n t kmax tlimit_per_k [shard nshards] [--only code,code]
Appends JSON lines to results/single_n{n}_t{t}.jsonl (resumable)."""
import itertools as it, json, os, sys, time
import ht, search

n, t, kmax, tl = map(int, sys.argv[1:5])
shard, nsh = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 and not sys.argv[5].startswith('-') else (0, 1)
only = None
if '--only' in sys.argv:
    only = set(map(int, sys.argv[sys.argv.index('--only') + 1].split(',')))
kmin_arg = int(sys.argv[sys.argv.index('--kmin') + 1]) if '--kmin' in sys.argv else None
types = json.load(open('types.json'))['%d_%d' % (n, t)]
os.makedirs('results', exist_ok=True)
out = 'results/single_n%d_t%d%s.jsonl' % (n, t, '' if nsh == 1 else '_s%d' % shard)
done = {}
if os.path.exists(out):
    for l in open(out):
        r = json.loads(l)
        done[r['code']] = r
lin = ht.canon(0, t, n)
f = open(out, 'a')
for i, c in enumerate(types):
    if i % nsh != shard or (only and c not in only):
        continue
    if c in done and (done[c]['status'] in ('found', 'pc', 'lin') or (only is None)):
        continue
    if ht.is_pc(c, t, n):
        r = dict(code=c, status='pc')
    elif c == lin:
        r = dict(code=c, status='lin')
    else:
        t0 = time.time()
        kmin = kmin_arg or t - 2
        mode = 'twin1'
        k, x = search.find(n, [(t, c)], kmin, kmax, tl, twin=1)
        if k is None and '--general' in sys.argv:
            mode = 'general'
            k, x = search.find(n, [(t, c)], kmin, kmax, tl)
        if k is None:
            r = dict(code=c, status=x[0], k=x[1], kmin=kmin, time=round(time.time() - t0, 1))
        else:
            cert = dict(n=n, k=k, name='n%d_t%d_code%d' % (n, t, c),
                        family=[dict(t=t, pos=[T for j, T in enumerate(it.combinations(range(t), n)) if c >> j & 1])],
                        base_pos=[T for j, T in enumerate(it.combinations(range(k), n)) if x['base'] >> j & 1],
                        a=x['a'], b=x['b'])
            r = dict(code=c, status='found', mode=mode, k=k, time=round(time.time() - t0, 1), cert=cert)
    f.write(json.dumps(r) + '\n')
    f.flush()
    print(i, c, r['status'], r.get('k'), r.get('time'), flush=True)
