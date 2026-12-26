#!/usr/bin/env python3
"""check_truth.py TRUTH_DIR OUTPUT_DIR : compare raw count tables with the hand-derived expectation."""
import sys
t, od = sys.argv[1:3]; bad = 0; want = {}
for l in open(t + '/expected.tsv').read().split('\n')[1:]:
    if l: c, k, g, *v = l.split('\t'); want[c, k, g] = v
got = {}
for c in ('SE', 'MXE', 'A3SS', 'A5SS', 'RI'):
    gene = {}
    for l in open('%s/fromGTF.%s.txt' % (od, c)).read().split('\n')[1:]:
        if l: f = l.split('\t'); gene[f[0]] = f[1].strip('"')
    for k in ('JC', 'JCEC'):
        for l in open('%s/%s.raw.input.%s.txt' % (od, k, c)).read().split('\n')[1:]:
            if l:
                f = l.split('\t'); key = (c, k, gene[f[0]])
                if key in got: bad += 1; print('two events for', key)
                got[key] = f[1:5]
for k in sorted(want.keys() | got.keys()):
    if want.get(k) != got.get(k): bad += 1; print('MISMATCH', *k, 'expected', want.get(k), 'got', got.get(k))
print('truth set: %d expected rows, %d problems: %s' % (len(want), bad, 'FAIL' if bad else 'PASS')); sys.exit(bool(bad))
