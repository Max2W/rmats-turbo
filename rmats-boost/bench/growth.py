#!/usr/bin/env python3
"""growth.py DATA(12 samples) WORK : how many genes would need recomputing when one more sample joins a cohort."""
import os, subprocess, sys
D, W = sys.argv[1:3]; X = os.environ['RMX']; os.makedirs(W); prev = None; base = [D + '/s%d.bam' % i for i in range(12)]
print('samples\tevents\tgenes_with_events\tevents_added\tevents_removed\tgenes_with_changed_events\tevents_whose_ID_changed')
for n in range(2, 13):
    o = '%s/%d' % (W, n); os.makedirs(o); open(o + '/b', 'w').write(','.join(base[:n]) + '\n')
    subprocess.run([X, '--b1', o + '/b', '--gtf', D + '/annotation.gtf', '--readLength', '101', '-t', 'paired', '--nthread', '4', '--statoff', '--od', o + '/od', '--tmp', o + '/tmp'], check=True, stdout=subprocess.DEVNULL)
    ev = {}
    for c in ('SE', 'MXE', 'A3SS', 'A5SS', 'RI'):
        for l in open('%s/od/fromGTF.%s.txt' % (o, c)).read().split('\n')[1:]:
            if l: f = l.split('\t'); ev[(c,) + tuple(f[1:])] = f[0]
    if prev: a, r = ev.keys() - prev.keys(), prev.keys() - ev.keys(); print(n, len(ev), len({k[1] for k in ev}), len(a), len(r), len({k[1] for k in a | r}), sum(prev[k] != ev[k] for k in ev.keys() & prev.keys()), sep='\t', flush=True)
    prev = ev
