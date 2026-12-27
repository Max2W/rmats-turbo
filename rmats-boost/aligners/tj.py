import subprocess,re,pickle,collections
ann,nov=pickle.load(open('junc.pkl','rb'));C=re.compile(r'(\d+)([MN])')
for s in('a1','a2','b1','b2'):
    n=collections.Counter()
    for l in subprocess.Popen(f'samtools view ../bam/truth.{s}/out.bam',shell=True,stdout=subprocess.PIPE,text=True).stdout:
        f=l.split('\t',6)
        if 'N' not in f[5]:continue
        x=int(f[3])
        for a,o in C.findall(f[5]):
            a=int(a)
            if o=='N':n['nov' if (f[2],x-1,x+a-1) in nov else 'ann']+=1
            x+=a
    for k,v in n.items():print(s,k,v)
