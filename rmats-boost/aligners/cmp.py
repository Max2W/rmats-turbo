import sys,numpy as np
ev=['SE','A5SS','A3SS','RI','MXE']
def load(d,e):
    L=[l.rstrip('\n').split('\t') for l in open(f'rm/{d}/{e}.MATS.JC.txt')];h=L[0]
    i0=5 # after GeneSymbol: ID, Gene, sym, chr, strand
    i1=h.index('ID',1);c={n:i for i,n in enumerate(h)};o={}
    for r in L[1:]:
        cnt=[int(x) for n in('IJC_SAMPLE_1','SJC_SAMPLE_1','IJC_SAMPLE_2','SJC_SAMPLE_2') for x in r[c[n]].split(',')]
        d1=r[c['IncLevelDifference']]
        o[(r[1],)+tuple(r[3:i1])]=(cnt,float(d1) if d1!='NA' else None,float(r[c['FDR']]) if r[c['FDR']]!='NA' else 1.)
    return o
ref=sys.argv[1]
for d in sys.argv[2:]:
    n=[0]*7;dp=[];C=[[],[]];same=tot=0
    for e in ev:
        A,B=load(ref,e),load(d,e);K=A.keys()&B.keys()
        fa={k for k,v in A.items() if sum(v[0])>=80 and v[1] is not None};fb={k for k,v in B.items() if sum(v[0])>=80 and v[1] is not None}
        sig=lambda X:{k for k,v in X.items() if v[2]<.05 and v[1] is not None and abs(v[1])>=.05 and sum(v[0])>=80}
        sa,sb=sig(A),sig(B)
        for i,x in enumerate((len(A),len(B),len(K),len(fa&fb),len(sa),len(sb),len(sa&sb))):n[i]+=x
        dp+=[abs(A[k][1]-B[k][1]) for k in fa&fb]
        for k in fa&K:C[0].append(sum(A[k][0]));C[1].append(sum(B[k][0]))
        same+=sum(A[k][0]==B[k][0] for k in K)
    dp=np.array(dp)
    print(f'{d} vs {ref}: events {n[0]}/{n[1]} shared {n[2]} identical counts {same} ({same/n[2]:.1%}); >=80 reads both {n[3]}; total reads ratio {sum(C[1])/sum(C[0]):.3f}; |ddPSI| median {np.median(dp):.4f} p95 {np.quantile(dp,.95):.4f} >0.1: {(dp>.1).mean():.2%}; sig {n[4]}/{n[5]} shared {n[6]} jaccard {n[6]/(n[4]+n[5]-n[6]):.3f}')
