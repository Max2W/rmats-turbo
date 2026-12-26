#!/usr/bin/env python3
"""summarise.py raw.jsonl [out.tsv] : median [min-max] per case and program, and baseline/program ratios of medians."""
import collections, json, statistics as st, sys
D = collections.OrderedDict()
for l in open(sys.argv[1]):
    m = json.loads(l); D.setdefault((m['case'], m['program']), []).append(m)
K = ('wall', 'cpu', 'peak_pss_mb', 'end_bytes_mb', 'wchar_mb'); rows = []
for (c, p), M in D.items():
    for m in M: m['cpu'] = m['user'] + m['sys']
    r = {'case': c, 'program': p, 'n': len(M)}
    for k in K: v = [m[k] for m in M]; r[k] = st.median(v); r[k + '_min'], r[k + '_max'] = min(v), max(v)
    b = D.get((c, 'baseline')) or D.get((M[0]['dataset'] + '_t4', 'baseline')); r['speedup'] = st.median(m['wall'] for m in b) / r['wall'] if b else float('nan'); r['mem_ratio'] = r['peak_pss_mb'] / st.median(m['peak_pss_mb'] for m in b) if b else float('nan')
    rows.append(r); print('%-14s %-9s n=%d wall %7.2f [%.2f-%.2f] s  cpu %7.2f s  mem %6.1f MB  written %7.1f MB  speedup %5.2f  mem x%.2f' % (c, p, len(M), r['wall'], r['wall_min'], r['wall_max'], r['cpu'], r['peak_pss_mb'], r['wchar_mb'], r['speedup'], r['mem_ratio']))
if len(sys.argv) > 2:
    h = list(rows[0]); open(sys.argv[2], 'w').write('\n'.join(['\t'.join(h)] + ['\t'.join('%.4g' % r[k] if isinstance(r[k], float) else str(r[k]) for k in h) for r in rows]) + '\n')
