#!/usr/bin/env python3
"""Aggregate, shareable summary: timings, sizes and pass/fail only. No paths, sample, gene or host names, no counts per event."""
import json, os, re, statistics as st, sys
R, failed = sys.argv[1], sys.argv[2] != '0'; J = R + '/jobs'
def load(p):
    try: m = json.loads(open(p).read().strip().split('\n')[-1])
    except (OSError, ValueError): return None
    return {k: m[k] for k in ('rc', 'wall', 'user', 'sys', 'peak_rss_mb', 'peak_pss_mb', 'peak_scratch_mb', 'rchar_mb', 'wchar_mb')}
def stats(ms):
    ms = [m for m in ms if m]
    return {k: {'values': [m[k] for m in ms], 'median': st.median(m[k] for m in ms), 'min': min(m[k] for m in ms), 'max': max(m[k] for m in ms)} for k in ms[0]} if ms else None
dirs = sorted(os.listdir(J)); inp = [int(l.split()[1]) for l in open(R + '/inputs.private.txt')]
out = {'kit': 1, 'baseline_commit': '015c0305f87cdeec0edd56a99d5ab1689832fa40', 'overall': 'FAIL' if failed else 'PASS', 'n_bam': len(inp) - 1, 'bam_gb_total': round(sum(inp[:-1]) / 1e9, 1), 'gtf_mb': round(inp[-1] / 1e6), 'cpus': os.cpu_count()}
cfg = open(R + '/config.private.sh').read()
for k in ('CPUS', 'READ_TYPE', 'READ_LENGTH', 'REPEATS'):
    m = re.search(r'^%s=["\']?(\w+)' % k, cfg, re.M); out[k.lower()] = m and m.group(1)
for p in ('baseline', 'prototype'): out[p] = stats([load('%s/%s/measure.json' % (J, d)) for d in dirs if d.startswith(p + '.')])
for p, f in (('prep_baseline', 'base'), ('prep_prototype', 'proto')): out[p] = stats([load('%s/%s/%s.json' % (J, d, f)) for d in dirs if d.startswith('prep.')])
out['post_baseline'], out['post_prototype'] = load(J + '/post/base.json'), load(J + '/post/proto.json')
if out['baseline'] and out['prototype']: out['ratio_of_medians'] = {k: round(out['baseline'][k]['median'] / max(out['prototype'][k]['median'], 1e-9), 2) for k in ('wall', 'peak_pss_mb', 'peak_scratch_mb')}
try: t = open(R + '/compare.private.txt').read()
except OSError: t = ''
out['checks'] = [{'check': s.split('\n')[0], 'result': (re.search(r'RESULT (\w+)', s) or [0, 'ERROR'])[1], 'largest_p_relative_difference': float((re.search(r'p-abs: ([\d.e+-]+)', s) or [0, '0'])[1])} for s in t.split('== ')[1:]]
json.dump(out, open(R + '/summary.share.json', 'w'), indent=1); print(json.dumps({k: out.get(k) for k in ('overall', 'n_bam', 'bam_gb_total', 'ratio_of_medians')}))
