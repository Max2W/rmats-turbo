#!/usr/bin/env python3
"""complexity.py UPSTREAM PROTOTYPE_SRC : lines, bytes and lexical tokens, comments removed, for functionally matched parts."""
import re, sys, os
U, P = sys.argv[1:3]; pp = U + '/rMATS_pipeline/rmatspipeline/'
PARTS = {
 'upstream: driver (rmats.py)': [U + '/rmats.py'],
 'upstream: Cython pipeline': [pp + 'rmatspipeline.pyx', pp + 'rmatspipeline_declarations.pxd', pp + 'nogilbam.pxd', U + '/rMATS_pipeline/setup.py'],
 'upstream: statistics C': [U + '/rMATS_C/src/' + f for f in ('main.c', 'myfunc.c', 'util.c')] + [U + '/rMATS_C/include/' + f for f in ('global.h', 'myfunc.h', 'type.h', 'util.h')],
 'upstream: table scripts': [U + '/rMATS_P/' + f for f in ('paste.py', 'FDR.py', 'inclusion_level.py', 'joinFiles.py', 'summary.py')],
 'prototype: all': [P + '/' + f for f in sorted(os.listdir(P)) if f.endswith(('.hpp', '.cpp', '.c'))]}
def strip(p):
    s = open(p, errors='replace').read()
    if p.endswith(('.py', '.pyx', '.pxd')): s = re.sub(r'"""[\s\S]*?"""', '', s); s = re.sub(r'(?m)^\s*#.*$|\s#\s.*$', '', s)
    else: s = re.sub(r'/\*[\s\S]*?\*/', '', s); s = re.sub(r'(?m)(^|\s)//.*$', '', s)
    return s
tot = [0, 0, 0]
print('%-32s %6s %8s %8s' % ('part', 'lines', 'bytes', 'tokens'))
for n, fs in PARTS.items():
    L = B = T = 0
    for f in fs:
        s = strip(f); l = [x for x in s.split('\n') if x.strip()]; L += len(l); B += sum(len(x.strip()) for x in l); T += len(re.findall(r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|\w+|[^\s\w]', s))
    if n.startswith('up'): tot = [a + b for a, b in zip(tot, (L, B, T))]
    else: print('%-32s %6d %8d %8d' % ('upstream: total', *tot)); print('prototype / upstream: lines %.0f%%, bytes %.0f%%, tokens %.0f%%' % tuple(100 * x / y for x, y in zip((L, B, T), tot)))
    print('%-32s %6d %8d %8d' % (n, L, B, T))
