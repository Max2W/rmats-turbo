# ev.py aligner sample... : per-read score against the truth in the read names
import sys,re,subprocess,pickle,collections
ann,nov=pickle.load(open('sim/junc.pkl','rb'));C=re.compile(r'(\d+)([MIDNSHX=])')
def parse(pos,cg,_m={}):
    ops=_m.get(cg)
    if ops is None:ops=[(int(a),b) for a,b in C.findall(cg)];_m[cg]=ops if len(_m)<500000 else None;
    st=pos;x=pos;J=[]
    for i,(n,o) in enumerate(ops):
        if o=='S' and i==0:st=pos-n
        elif o in'MDX=':x+=n
        elif o=='N':J.append((x-1,x+n-1));x+=n
    return st,J
a=sys.argv[1];n=collections.Counter()
for s in sys.argv[2:]:
    p=subprocess.Popen(f'samtools view -@1 -F 0x900 bam/{a}.{s}/out.bam',shell=True,stdout=subprocess.PIPE,text=True)
    for l in p.stdout:
        f=l.split('\t',11);fl=int(f[1])
        if fl&4:continue
        nm=f[0].split(':');c=nm[1]
        n['aligned']+=1;uq='NH:i:1\t' in f[11] or f[11].rstrip().endswith('NH:i:1')
        if not uq:n['multi']+=1;continue
        # leftmost mate is forward for both strands here
        rev=bool(fl&16);tp,tc=(nm[4],nm[5]) if rev else (nm[2],nm[3])
        ts,tj=parse(int(tp),tc);st,J=parse(int(f[3]),f[5]);n['uniq']+=1
        good=c==f[2] and st==ts and J==tj;n['correct']+=good;n['tooth']+=0
        ok=set(tj) if c==f[2] else set()
        for j in J:n['jcall']+=1;n['jok']+=j in ok
        for j in tj:
            k='nov' if (c,)+j in nov else 'ann';n['t_'+k]+=1;n['r_'+k]+=c==f[2] and j in J
N=sum(int(subprocess.check_output(f"samtools view -c bam/truth.{s}/out.bam",shell=True)) for s in sys.argv[2:])
T=collections.Counter()
for l in open('sim/tj.txt'):
    s,k,v=l.split()
    if s in sys.argv[2:]:T[k]+=int(v)
print(f"{a}: reads {N} | unique&correct {n['correct']/N:.2%} | unique but wrong {(n['uniq']-n['correct'])/N:.2%} | multi {n['multi']/N:.2%} | none {1-n['aligned']/N:.2%} || junction precision {n['jok']/n['jcall']:.3%} recall annotated {n['r_ann']/T['ann']:.2%} unannotated {n['r_nov']/T['nov']:.2%}",flush=True)
