# sim.py sample cond seed npairs : 2x100 fr-firststrand reads with errors and SNPs + a BAM of the true alignments
import sys,random,pickle,gzip,subprocess,itertools,bisect
s,cond,seed,N=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]);T,use=pickle.load(open('m.pkl','rb'));r=random.Random(seed)
g={};n=None
for l in open('../ref/sub.fa'):
    if l[0]=='>':n=l[1:].split()[0];g[n]=[]
    else:g[n].append(l.strip().upper())
sr=random.Random(99);alt=str.maketrans('ACGT','GTAC')
for c in g:
    b=bytearray(''.join(g[c]),'ascii');p=0
    while 1:
        p+=int(sr.expovariate(1/1000))+1
        if p>=len(b):break
        b[p:p+1]=bytes(b[p:p+1]).translate(bytes.maketrans(b'ACGT',b'GTAC'))
    g[c]=b.decode()
w=[u[1+cond]*r.lognormvariate(0,.15) for u in use];cw=list(itertools.accumulate(w))
rc=str.maketrans('ACGTN','TGCAN')
def place(ex,off,a,b):
    # transcript [a,b) in genome order -> pos, cigar
    i=bisect.bisect_right(off,a)-1;x=ex[i][0]+a-off[i];pos=x;cg=[];left=b-a
    while 1:
        m=min(left,ex[i][1]-x);cg.append(f'{m}M');left-=m
        if not left:return pos,''.join(cg)
        i+=1;cg.append(f'{ex[i][0]-ex[i-1][1]}N');x=ex[i][0]
er=[.001+.009*(i/99)**3 for i in range(100)]
def err(q):
    if r.random()<.23:   # about 0.3 errors per read on average
        q=list(q)
        for i in r.choices(range(100),er,k=1+(r.random()<.25)):q[i]=r.choice('ACGT')
        q=''.join(q)
    return q
seqc={};f1=gzip.open(f'{s}_1.fq.gz','wt',compresslevel=1);f2=gzip.open(f'{s}_2.fq.gz','wt',compresslevel=1)
p=subprocess.Popen(f'samtools sort -@1 -m 500M -T {s}.t -o ../bam/truth.{s}/out.bam -',shell=True,stdin=subprocess.PIPE,text=True)
for c in g:p.stdin.write(f'@SQ\tSN:{c}\tLN:{len(g[c])}\n')
Q='I'*100
for k in range(N):
    t=use[bisect.bisect(cw,r.random()*cw[-1])][0];c,st,ex,_,_=T[t]
    if r.random()<.03:ex=[(ex[0][0],ex[-1][1])]   # unspliced pre-mRNA
    L=sum(b-a for a,b in ex);fl=min(L,max(105,int(r.gauss(200,45))));a=r.randint(0,L-fl);off=[0]
    for x,y in ex[:-1]:off.append(off[-1]+y-x)
    if len(ex)==1:left=g[c][ex[0][0]+a:ex[0][0]+a+100];right=g[c][ex[0][0]+a+fl-100:ex[0][0]+a+fl]
    else:
        if t not in seqc:seqc[t]=''.join(g[c][x:y] for x,y in ex)
        q=seqc[t];left=q[a:a+100];right=q[a+fl-100:a+fl]
    lp,lc=place(ex,off,a,a+100);rp,rcg=place(ex,off,a+fl-100,a+fl);left=err(left);right=err(right)
    nm=f'{s}.{k}:{c}:{lp+1}:{lc}:{rp+1}:{rcg}';R=right.translate(rc)[::-1]
    # firststrand: read 1 is antisense to the transcript
    if st=='+':f1.write(f'@{nm}\n{R}\n+\n{Q}\n');f2.write(f'@{nm}\n{left}\n+\n{Q}\n');fL,fR=163,83
    else:f1.write(f'@{nm}\n{left}\n+\n{Q}\n');f2.write(f'@{nm}\n{R}\n+\n{Q}\n');fL,fR=99,147
    tl=rp+100-lp if rp>=lp else 100
    p.stdin.write(f'{nm}\t{fL}\t{c}\t{lp+1}\t255\t{lc}\t=\t{rp+1}\t{tl}\t{left}\t{Q}\tNH:i:1\n{nm}\t{fR}\t{c}\t{rp+1}\t255\t{rcg}\t=\t{lp+1}\t{-tl}\t{right}\t{Q}\tNH:i:1\n')
f1.close();f2.close();p.stdin.close();print(s,p.wait())
