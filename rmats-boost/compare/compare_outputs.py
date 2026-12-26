#!/usr/bin/env python3
"""Compare two rMATS output directories (track A gate).

Exact text equality is required for every column except PValue and FDR, which may differ by
--p-rel (relative) or --p-abs (absolute), whichever is larger. Rows are matched by event class + gene +
chromosome + strand + every coordinate, IDs must agree across fromGTF, raw.input, MATS and
individualCounts files, multiplicities must match, and any change of an FDR call is listed.
Exit 0 only if nothing differs beyond tolerance. Use --require-bytes for byte equality.
"""
import argparse, collections, math, os, sys
CL = ['SE', 'MXE', 'A3SS', 'A5SS', 'RI']

def rows(p):
    with open(p) as f: L = f.read().split('\n')
    if L and L[-1] == '': L.pop()
    else: raise SystemExit('FAIL file does not end with a newline (partial?): ' + p)
    if not L: raise SystemExit('FAIL empty file: ' + p)
    h = L[0].split('\t'); R = [l.split('\t') for l in L[1:]]
    for i, r in enumerate(R):
        if len(r) != len(h): raise SystemExit('FAIL %s line %d has %d columns, header has %d' % (p, i + 2, len(r), len(h)))
    return h, R

def main():
    ap = argparse.ArgumentParser(description=__doc__); ap.add_argument('ref'); ap.add_argument('new')
    ap.add_argument('--p-rel', type=float, default=1e-3); ap.add_argument('--p-abs', type=float, default=1e-6)
    ap.add_argument('--alpha', type=float, nargs='*', default=[.01, .05, .1]); ap.add_argument('--require-bytes', action='store_true'); ap.add_argument('--quiet', action='store_true')
    ap.add_argument('--outcomes', nargs=2, help='read_outcomes_by_bam files of ref and new')
    a = ap.parse_args(); fail = []; note = []; st = collections.Counter(); worst = (0, '')
    def bad(m):
        fail.append(m)
    names = {d: {f for f in os.listdir(d) if f.endswith('.txt')} for d in (a.ref, a.new)}
    for f in sorted(names[a.ref] ^ names[a.new]): bad('file only in %s: %s' % ('ref' if f in names[a.ref] else 'new', f))
    for f in sorted(names[a.ref] & names[a.new]):
        same = open(os.path.join(a.ref, f), 'rb').read() == open(os.path.join(a.new, f), 'rb').read(); st['files'] += 1; st['files_identical'] += same
        if same: continue
        if a.require_bytes: bad('bytes differ: ' + f); continue
        try: (h, R), (h2, Q) = rows(os.path.join(a.ref, f)), rows(os.path.join(a.new, f))
        except SystemExit as e: bad(str(e)); continue
        if h != h2: bad('header differs: ' + f); continue
        if f == 'summary.txt' or 'raw.input' in f or 'individualCounts' in f:
            if R != Q: bad('%s: %d rows differ' % (f, sum(x != y for x, y in zip(R, Q)) + abs(len(R) - len(Q))))
            continue
        k = [i for i, c in enumerate(h[:h.index('IJC_SAMPLE_1')] if 'IJC_SAMPLE_1' in h else h) if c not in ('ID', 'geneSymbol')]
        key = lambda r: tuple(r[i] for i in k); A, B = collections.defaultdict(list), collections.defaultdict(list)
        for r in R: A[key(r)].append(r)
        for r in Q: B[key(r)].append(r)
        for x in A.keys() - B.keys(): bad('%s missing event %s' % (f, ' '.join(x)))
        for x in B.keys() - A.keys(): bad('%s extra event %s' % (f, ' '.join(x)))
        for x in A.keys() & B.keys():
            if len(A[x]) != len(B[x]): bad('%s multiplicity %s: %d vs %d' % (f, x, len(A[x]), len(B[x]))); continue
            for r, q in zip(A[x], B[x]):
                for c, u, v in zip(h, r, q):
                    if u == v: continue
                    if c in ('PValue', 'FDR') and 'NA' not in (u, v):
                        p, w = float(u), float(v); d = abs(p - w); rel = d / max(abs(p), abs(w), 1e-300); st['p_text_diff'] += 1
                        if math.isnan(p) != math.isnan(w) or (d > a.p_abs and rel > a.p_rel): bad('%s %s %s: %s vs %s' % (f, x, c, u, v))
                        if d > a.p_abs and rel > worst[0]: worst = (rel, '%s %s %s vs %s' % (f, c, u, v))
                        if c == 'FDR':
                            for t in a.alpha:
                                if (p <= t) != (w <= t): bad('%s call changed at FDR %g: %s %s vs %s' % (f, t, x, u, v))
                    else: bad('%s %s %s: %s vs %s' % (f, ' '.join(x), c, u, v))
        if [r[0] for r in R] != [q[0] for q in Q]: bad('row/ID order differs: ' + f)
    # cross-file ID joins inside the new directory
    for c in CL:
        try:
            d = {r[0]: r[1:] for r in rows('%s/fromGTF.%s.txt' % (a.new, c))[1]}; n = len(rows('%s/fromGTF.%s.txt' % (a.new, c))[1])
            if len(d) != n: bad('duplicate IDs in fromGTF.' + c)
            for j in ('JC', 'JCEC'):
                raw = {r[0]: r[1:] for r in rows('%s/%s.raw.input.%s.txt' % (a.new, j, c))[1]}; h, M = rows('%s/%s.MATS.%s.txt' % (a.new, c, j)); w = h.index('ID', 1)
                for r in M:
                    if r[0] != r[w] or r[1:w] != d.get(r[0]) or r[w + 1:w + 7] != raw.get(r[0]): bad('%s.MATS.%s ID %s does not join to its definition and counts' % (c, j, r[0]))
                st['events_' + j] += len(M)
        except (OSError, SystemExit) as e: bad(str(e))
    if a.outcomes:
        x, y = [[l for l in open(p).read().split('\n')] for p in a.outcomes]
        if x != y: bad('per-BAM read outcomes differ')
        else: st['outcome_lines_equal'] = len(x)
    if not a.quiet: print(dict(st)); print('largest p/FDR relative difference above p-abs: %.3g %s' % worst)
    for m in fail[:25]: print('  -', m)
    print('RESULT', 'FAIL (%d differences)' % len(fail) if fail else 'PASS'); sys.exit(bool(fail))
main()
