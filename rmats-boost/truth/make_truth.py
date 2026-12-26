#!/usr/bin/env python3
"""Small hand-derived truth set: every event class on both strands.

Reads are 20 nt, single end, uniquely mapped, anchor 1. Each gene below lists how many reads support each
feature. The expected counts in EXPECT were written by hand from the rMATS definitions, not from
any program's output. Sample 1 holds each read once, sample 2 twice, sample 3 is an empty BAM
(zero coverage), so groups are 2 vs 1 (unequal).
"""
import pysam, sys, os
RL = 20
def j(*blocks): return blocks                       # aligned blocks, 0-based half open, gene offsets
E1, E2, E3, E4 = (100, 200), (300, 400), (500, 600), (700, 800)
G = {  # name: (transcripts, [(copies, blocks)])
 'SE':   ([[E1, E2, E3], [E1, E3]],                 # 3 up-exon, 2 exon-down, 4 skipping, 5 inside, 1 irrelevant
          [(3, j((190, 200), (300, 310))), (2, j((395, 400), (500, 515))), (4, j((189, 200), (500, 509))), (5, j((330, 350))), (1, j((120, 140)))]),
 'TINY': ([[E1, (300, 310), E3], [E1, E3]],         # one read crossing both junctions counts once for the event
          [(3, j((195, 200), (300, 310), (500, 505))), (2, j((190, 200), (500, 510)))]),
 'MXE':  ([[E1, E2, E4], [E1, E3, E4]],
          [(1, j((190, 200), (300, 310))), (2, j((390, 400), (700, 710))), (3, j((320, 340))), (4, j((190, 200), (500, 510))), (5, j((590, 600), (700, 710))), (6, j((520, 540)))]),
 'ALTR': ([[E1, (300, 400)], [E1, (340, 400)]],     # alternative left edge of the right exon: A3SS on +, A5SS on -
          [(2, j((190, 200), (300, 310))), (3, j((190, 200), (340, 350))), (4, j((330, 350))), (5, j((305, 325))), (1, j((360, 380)))]),
 'ALTL': ([[(100, 200), E2], [(100, 160), E2]],     # alternative right edge of the left exon: A5SS on +, A3SS on -
          [(1, j((190, 200), (300, 310))), (6, j((150, 160), (300, 310))), (2, j((150, 170))), (3, j((170, 190))), (1, j((110, 130)))]),
 'RI':   ([[E1, E2], [(100, 400)]],
          [(2, j((190, 210))), (3, j((290, 310))), (4, j((230, 250))), (5, j((190, 200), (300, 310)))]),
}
# gene -> class on (+,-), JC (I, S), JCEC (I, S) for the + strand; MXE swaps I and S on the - strand
EXPECT = {'SE': (('SE', 'SE'), (5, 4), (10, 4)), 'TINY': (('SE', 'SE'), (3, 2), (3, 2)), 'MXE': (('MXE', 'MXE'), (3, 9), (6, 15)),
          'ALTR': (('A3SS', 'A5SS'), (6, 3), (11, 3)), 'ALTL': (('A5SS', 'A3SS'), (3, 6), (6, 6)), 'RI': (('RI', 'RI'), (5, 5), (9, 5))}
def main(out):
    out = os.path.abspath(out); os.makedirs(out); gtf = []; reads = []; exp = []
    for si, strand in enumerate('+-'):
        for gi, (n, (txs, rs)) in enumerate(G.items()):
            gene, base = n + ('P' if strand == '+' else 'M'), 10000 * (1 + gi + len(G) * si)
            for t, ex in enumerate(txs):
                for a, b in ex: gtf.append('chr1\ttruth\texon\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s.%d"; gene_name "%s";' % (base + a + 1, base + b, strand, gene, gene, t, gene))
            for c, bl in rs: reads += [(base, bl, None)] * c
            cl, jc, je = EXPECT[n]; jc, je = [x[::-1] if n == 'MXE' and si else x for x in (jc, je)]
            for k, (i, s) in (('JC', jc), ('JCEC', je)): exp.append((cl[si], k, gene, '%d,%d' % (i, 2 * i), '%d,%d' % (s, 2 * s), '0', '0'))
    # reads that must be ignored: multi-mapped, wrong length, clipped, not matching any annotated junction
    reads += [(10000, ((190, 200), (300, 310)), 'multi'), (10000, ((190, 200), (300, 309)), 'short'), (10000, ((190, 200), (300, 310)), 'clip'), (10000, ((190, 200), (320, 330)), 'unknown')]
    open(out + '/truth.gtf', 'w').write('\n'.join(gtf) + '\n')
    open(out + '/expected.tsv', 'w').write('class\tmode\tgene\tI1\tS1\tI2\tS2\n' + ''.join('\t'.join(e) + '\n' for e in exp))
    h = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 1000000}]}
    for s, copies in enumerate((1, 2, 0)):
        R = []
        for r, (base, bl, kind) in enumerate(reads):
            for c in range(copies):
                a = pysam.AlignedSegment(); n = sum(y - x for x, y in bl); cg = []
                for q, (x, y) in enumerate(bl):
                    if q: cg.append((3, x - bl[q - 1][1]))
                    cg.append((0, y - x))
                if kind == 'clip': cg = [(4, 2), (0, cg[0][1] - 2)] + cg[1:]
                a.query_name = 'r%d.%d' % (r, c); a.flag = 0; a.reference_id = 0; a.reference_start = base + bl[0][0] + (2 if kind == 'clip' else 0); a.mapping_quality = 60
                a.cigartuples = cg; a.query_sequence = 'A' * n; a.query_qualities = pysam.qualitystring_to_array('I' * n); a.set_tag('NH', 2 if kind == 'multi' else 1); R.append(a)
        with pysam.AlignmentFile('%s/s%d.bam' % (out, s), 'wb', header=h) as f:
            for a in sorted(R, key=lambda a: a.reference_start): f.write(a)
    open(out + '/b1.txt', 'w').write('%s/s0.bam,%s/s1.bam\n' % (out, out)); open(out + '/b2.txt', 'w').write(out + '/s2.bam\n')
if __name__ == '__main__': main(sys.argv[1])
