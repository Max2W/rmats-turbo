#!/usr/bin/env python3
"""Deterministic synthetic annotation + per-sample transcript abundances.

Outputs (in --out): annotation.gtf, transcripts.tsv (for gen_reads), weights_<sample>.f64,
truth_usage.tsv (which genes had isoform usage shifted between the groups).
All five event types arise on both strands. No real annotation is used: size
distributions are chosen to be mammal-like (heavy-tailed), not fitted to a real one.
"""
import argparse, os, json
import numpy as np

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--genes', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--density', type=float, default=1.0,
                    help='multiplies the mean number of isoforms per gene (event density)')
    ap.add_argument('--exons', type=float, default=8.0, help='median exons per multi-exon gene')
    ap.add_argument('--n1', type=int, default=3)
    ap.add_argument('--n2', type=int, default=3)
    ap.add_argument('--chroms', type=int, default=24)
    ap.add_argument('--overlap', type=float, default=0.08, help='fraction of genes overlapping the previous one')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    r = np.random.default_rng(a.seed)
    pos = [10000] * a.chroms
    prev_start = [10000] * a.chroms
    gtf = open(os.path.join(a.out, 'annotation.gtf'), 'w')
    txf = open(os.path.join(a.out, 'transcripts.tsv'), 'w')
    tru = open(os.path.join(a.out, 'truth_usage.tsv'), 'w')
    tru.write('gene\tshifted\n')
    ns = a.n1 + a.n2
    weights = [[] for _ in range(ns)]
    ntx = 0
    for g in range(a.genes):
        c = int(r.integers(a.chroms))
        strand = '+' if r.random() < .5 else '-'
        single = r.random() < 0.25
        n = 1 if single else int(np.clip(round(r.lognormal(np.log(a.exons), .75)), 2, 120))
        start = pos[c] + int(r.integers(2000, 30000))
        if r.random() < a.overlap:
            start = prev_start[c] + int(r.integers(50, 3000))
        ex = []
        p = start
        for i in range(n):
            L = int(np.clip(r.lognormal(np.log(130), .5), 30, 2000))
            if i in (0, n - 1):
                L = int(np.clip(r.lognormal(np.log(400), .7), 60, 6000))
            ex.append((p, p + L - 1))
            p += L + int(np.clip(r.lognormal(np.log(1500), 1.2), 70, 100000))
        prev_start[c] = start
        pos[c] = max(pos[c], ex[-1][1])
        # variant pools shared by the isoforms of the gene
        alt5 = {i: ex[i][1] - int(r.integers(4, max(5, (ex[i][1] - ex[i][0]) // 2))) for i in range(n - 1) if r.random() < .25}
        alt3 = {i: ex[i][0] + int(r.integers(4, max(5, (ex[i][1] - ex[i][0]) // 2))) for i in range(1, n) if r.random() < .25}
        mxe = [i for i in range(1, n - 2) if r.random() < .06]
        iso = 1 if single else 1 + int(np.clip(round(r.lognormal(np.log(3.0 * a.density), .9)), 0, 150))
        seen, txs = set(), []
        for t in range(iso):
            lo, hi = 0, n
            if t and n > 3 and r.random() < .3:
                lo = int(r.integers(0, n - 2)); hi = int(r.integers(lo + 2, n + 1))
            chain, i = [], lo
            while i < hi:
                s, e = ex[i]
                if t:
                    if lo < i < hi - 1 and r.random() < .08:
                        i += 1; continue
                    if i in mxe and i + 1 < hi - 1 and r.random() < .7:
                        # exactly one of the pair (i, i+1)
                        k = i + int(r.integers(2)); chain.append(ex[k]); i += 2; continue
                    if i in alt5 and i < hi - 1 and r.random() < .3: e = alt5[i]
                    if i in alt3 and i > lo and r.random() < .3 and alt3[i] < e - 10: s = alt3[i]
                    if i + 1 < hi and r.random() < .03 and ex[i + 1][0] - e < 3000:
                        chain.append((s, ex[i + 1][1])); i += 2; continue
                chain.append((s, e)); i += 1
            k = tuple(chain)
            if chain and k not in seen:
                seen.add(k); txs.append(chain)
        expr = 0.0 if r.random() < .3 else float(r.lognormal(0, 1.8))
        conc = r.dirichlet(np.full(len(txs), .8))
        shifted = len(txs) > 1 and r.random() < .2
        conc2 = r.dirichlet(np.full(len(txs), .8)) if shifted else conc
        gid = 'ENSG%011d' % (g + 1)
        tru.write('%s\t%d\n' % (gid, shifted))
        for t, chain in enumerate(txs):
            ln = sum(e - s + 1 for s, e in chain)
            att = 'gene_id "%s"; transcript_id "ENST%011d"; gene_name "GN%d";' % (gid, ntx + 1, g + 1)
            for s, e in chain:
                gtf.write('chr%d\tsynth\texon\t%d\t%d\t.\t%s\t.\t%s\n' % (c + 1, s, e, strand, att))
            txf.write('%d\t%s\t%d\t%s\n' % (c, strand, g, ','.join('%d-%d' % x for x in chain)))
            ntx += 1
            eff = max(ln - 150, 20)
            for j in range(ns):
                u = conc if j < a.n1 else conc2
                weights[j].append(expr * u[t] * eff)
        # biological noise per replicate
        for j in range(ns):
            for t in range(len(txs)):
                weights[j][-1 - t] *= float(r.lognormal(0, .25))
    for j in range(ns):
        np.asarray(weights[j], dtype='<f8').tofile(os.path.join(a.out, 'weights_%d.f64' % j))
    with open(os.path.join(a.out, 'chroms.tsv'), 'w') as f:
        for c in range(a.chroms):
            f.write('chr%d\t%d\n' % (c + 1, pos[c] + 200000))
    json.dump(vars(a) | {'transcripts': ntx}, open(os.path.join(a.out, 'annotation_params.json'), 'w'), indent=1)
    print(a.out, 'genes', a.genes, 'transcripts', ntx)

main()
