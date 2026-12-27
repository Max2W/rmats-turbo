import sys,numpy as np
exec(open('cmp.py').read().split('ref=sys')[0])
T={e:load('sim_truth',e) for e in ev}
for d in sys.argv[1:]:
    er=[];nt=nf=tp=fp=0;tr=[0,0];miss=0;nT=0
    for e in ev:
        B=load(d,e);A=T[e]
        good=lambda v:v[1] is not None and sum(v[0][:4])>=20 and sum(v[0][4:])>=20
        sig=lambda v:good(v) and v[2]<.05 and abs(v[1])>=.05
        for k,v in A.items():
            if not good(v):continue
            nT+=1;b=B.get(k)
            if b is None or b[1] is None:miss+=1
            else:er.append(abs(b[1]-v[1]))
            tr[0]+=sum(v[0]);tr[1]+=sum(b[0]) if b else 0
        s={k for k,v in A.items() if sig(v)};q={k for k,v in B.items() if sig(v)}
        nt+=len(s);nf+=len(q);tp+=len(s&q)
    er=np.array(er);print(f'{d}: events {nT}, missing {miss/nT:.2%}, reads {tr[1]/tr[0]:.1%} of true, |dPSI error| mean {er.mean():.4f} p95 {np.quantile(er,.95):.4f} >0.1 {(er>.1).mean():.2%}; true significant {nt}, found {tp} ({tp/nt:.1%}), called {nf}, wrong calls {(nf-tp)/nf:.1%}')
