#!/usr/bin/env python3
"""reuse.py DATA WORK RESULTS.jsonl [repeats] : cost of prep, post, statistics-only, fixed-event-set and add-one-sample runs."""
import json, os, shutil, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__)); D, W, res = [os.path.abspath(p) for p in sys.argv[1:4]]; reps = int(sys.argv[4]) if len(sys.argv) > 4 else 3
R, X = os.environ['RMATS'], os.environ['RMX']; os.makedirs(W); b = [open(D + '/b%d.txt' % k).read().strip() for k in (1, 2)]; P = {'baseline': ['python3', R + '/rmats.py'], 'prototype': [X]}
last = b[1].split(',')[-1]; five = ','.join(b[1].split(',')[:-1]); open(W + '/last.txt', 'w').write(last + '\n'); open(W + '/five.txt', 'w').write(five + '\n')
def go(name, prog, r, args, dirs):
    j = W + '/m.json'; open(j, 'w').close(); c = subprocess.run(['python3', here + '/measure.py', '--json', j, '--label', name, '--log', W + '/log', '--scratch', *dirs, '--'] + P[prog] + args + ['--nthread', '4'], stdout=subprocess.DEVNULL, env=dict(os.environ, TMPDIR=W))
    m = json.loads(open(j).read()); m.pop('cmd'); m.update(case=name, program=prog, repeat=r, dataset='base', threads=4, extra=[]); assert m['rc'] == 0, open(W + '/log').read()[-500:]
    open(res, 'a').write(json.dumps(m) + '\n'); print(name, prog, r, m['wall'], m['peak_pss_mb'], m['end_bytes_mb'], flush=True)
def size(d): return sum(os.path.getsize(os.path.join(a, f)) for a, _, F in os.walk(d) for f in F)
for r in range(reps):
    for p in P:
        d = '%s/%s.%d' % (W, p, r); os.makedirs(d); G = ['--gtf', D + '/annotation.gtf', '--readLength', '101', '-t', 'paired']; B = ['--b1', D + '/b1.txt', '--b2', D + '/b2.txt'] + G
        t, o = d + '/tmp', d + '/od'
        go('prep_first5', p, r, ['--b1', D + '/b1.txt', '--b2', W + '/five.txt'] + G + ['--task', 'prep', '--tmp', t, '--od', o], [t])
        go('prep_added1', p, r, ['--b1', W + '/last.txt'] + G + ['--task', 'prep', '--tmp', t, '--od', o], [t]); store = sum(os.path.getsize(t + '/' + f) for f in os.listdir(t) if f.endswith(('.rmats', '.rmx')))
        go('post_all6', p, r, B + ['--task', 'post', '--tmp', t, '--od', o], [t, o]); shutil.rmtree(o + '/tmp', ignore_errors=True)
        s = d + '/stat'; os.makedirs(s); [shutil.copy(o + '/' + f, s) for f in os.listdir(o) if f.startswith('fromGTF.') and 'novel' not in f or 'raw.input' in f]
        go('stat_only', p, r, ['--task', 'stat', '--od', s, '--tmp', d + '/st'], [s]); f = d + '/fes'; os.makedirs(f); [shutil.copy(o + '/' + q, f) for q in os.listdir(o) if q.startswith('fromGTF.') and 'novel' not in q]
        go('post_fixed_events', p, r, B + ['--task', 'post', '--tmp', t, '--od', d + '/o2', '--fixed-event-set', f], [t, d + '/o2'])
        if r == 0: print(p, 'store bytes', store, 'final output bytes', size(o)); open(res, 'a').write(json.dumps({'case': 'store_size', 'program': p, 'store_bytes': store, 'output_bytes': size(o)}) + '\n')
        if r == 0 and p == 'prototype':
            for q in ('od', 'stat'): subprocess.run(['python3', here + '/../compare/compare_outputs.py', W + '/baseline.0/' + q, d + '/' + q, '--quiet'], check=True)
    for p in P: (r and shutil.rmtree('%s/%s.%d' % (W, p, r)))
