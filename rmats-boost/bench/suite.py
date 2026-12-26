#!/usr/bin/env python3
"""suite.py DATA_ROOT RUN_ROOT RESULTS.jsonl [case-regex] [repeats] [first-repeat] : repeated, interleaved, fresh-directory runs.

Every program starts from BAM + GTF in a new directory. After the first repeat of each prototype case its
output is compared with the baseline output of the same dataset and options; a mismatch stops the suite,
so no timing is kept for wrong results. Set RMATS (built baseline) and RMX (prototype binary).
"""
import json, os, re, shutil, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__)); data, runs, res = [os.path.abspath(p) for p in sys.argv[1:4]]
pat = sys.argv[4] if len(sys.argv) > 4 else '.'; reps = int(sys.argv[5]) if len(sys.argv) > 5 else 3; first = int(sys.argv[6]) if len(sys.argv) > 6 else 0
R, X = os.environ['RMATS'], os.environ['RMX']; SE = {'holdout': ('single', 75)}
CASES = []   # name, dataset, program, threads, extra args
for d in ('base', 'dp025', 'dp4', 'denslo', 'denshi', 'rep2', 'rep6', 'rep12', 'holdout'):
    CASES += [(d + '_t4', d, 'baseline', 4, []), (d + '_t4', d, 'prototype', 4, [])]
for t in (1, 2): CASES += [('base_t%d' % t, 'base', p, t, []) for p in ('baseline', 'prototype')]
CASES += [('base_n4s1', 'base', 'baseline', 4, ['--tstat', '1']), ('base_n1s4', 'base', 'baseline', 1, ['--tstat', '4']), ('base_n4s1', 'base', 'prototype', 4, ['--tstat', '1']), ('base_n1s4', 'base', 'prototype', 1, ['--tstat', '4'])]
CASES += [('base_statoff', 'base', 'baseline', 4, ['--statoff']), ('base_statoff', 'base', 'prototype', 4, ['--statoff'])]
CASES += [('base_legacy', 'base', 'prototype', 4, ['--solver', 'legacy']), ('denshi_index', 'denshi', 'prototype', 4, ['--count-mode', 'index']), ('base_index', 'base', 'prototype', 4, ['--count-mode', 'index']), ('base_store', 'base', 'prototype', 4, ['--keep-store'])]
CASES += [('base_hybrid', 'base', 'hybrid', 4, []), ('dp4_hybrid', 'dp4', 'hybrid', 4, [])]
def cmd(prog, d, t, extra, run):
    rt, rl = SE.get(d, ('paired', 101)); D = data + '/' + d
    a = ['--b1', D + '/b1.txt', '--b2', D + '/b2.txt', '--gtf', D + '/annotation.gtf', '--readLength', str(rl), '-t', rt, '--od', run + '/od', '--tmp', run + '/tmp', '--nthread', str(t)] + extra
    return {'baseline': ['python3', R + '/rmats.py'] + a, 'prototype': [X] + a, 'hybrid': ['bash', here + '/hybrid.sh'] + a}[prog]
def go(name, d, prog, t, extra, r):
    run = '%s/%s.%s.%d' % (runs, name, prog, r); os.makedirs(run)      # fails if it exists
    env = dict(os.environ, TMPDIR=run); subprocess.run(['python3', here + '/measure.py', '--json', run + '/m.json', '--label', '%s|%s|%d' % (name, prog, r), '--log', run + '/log', '--scratch', run, '--'] + cmd(prog, d, t, extra, run), env=env, stdout=subprocess.DEVNULL)
    m = json.loads(open(run + '/m.json').read().strip().split('\n')[-1]); m.pop('cmd', None); m.update(case=name, dataset=d, program=prog, threads=t, extra=extra, repeat=r)
    m['stages'] = {k: float(v) for k, v in re.findall(r'^(\w+): ([\d.e+-]+)$', open(run + '/log').read(), re.M)}
    if m['rc']: sys.exit('run failed: ' + run)
    if r == 0 and prog != 'baseline':
        shutil.rmtree(run + '/od/tmp', ignore_errors=True); ref = '%s/%s_t4.baseline.0/od' % (runs, d) if '--statoff' not in extra else '%s/base_statoff.baseline.0/od' % runs
        c = subprocess.run(['python3', here + '/../compare/compare_outputs.py', ref, run + '/od'], capture_output=True, text=True); m['verified'] = c.returncode == 0; m['verify'] = c.stdout.strip().split('\n')
        if c.returncode: open(res, 'a').write(json.dumps(m) + '\n'); sys.exit('OUTPUT MISMATCH %s\n%s' % (run, c.stdout))
    if r == 0 and prog == 'baseline': shutil.rmtree(run + '/od/tmp', ignore_errors=True)
    if not (r == 0 and prog == 'baseline'): shutil.rmtree(run)
    open(res, 'a').write(json.dumps(m) + '\n'); print(name, prog, r, m['wall'], m['peak_rss_mb'], m['peak_scratch_mb'], flush=True)
for r in range(first, reps):
    for c in CASES:
        if re.search(pat, c[0]) and os.path.isdir(data + '/' + c[1]): go(*c, r)
