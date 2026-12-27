# choose expressed transcripts and weights; hold 10% of non-first transcripts out of the annotation given to the aligners
import re,random,pickle,collections
random.seed(7);T={};G=collections.defaultdict(list);lines=[]
for l in open('../ref/sub.gtf'):
    if l[0]=='#':continue
    f=l.split('\t')
    if f[2]!='exon':continue
    t=re.search('transcript_id "([^"]+)',f[8])[1];g=re.search('gene_id "([^"]+)',f[8])[1];ty=re.search('transcript_type "([^"]+)',f[8])[1]
    if t not in T:T[t]=[f[0],f[6],[],g,ty];G[g].append(t)
    T[t][2].append((int(f[3])-1,int(f[4])))
for t in T.values():t[2].sort()
ok={'protein_coding','processed_transcript','lincRNA','retained_intron','nonsense_mediated_decay','antisense'}
use=[];ds=set();held=set()
for g,ts in G.items():
    c=[t for t in ts if T[t][4] in ok and sum(b-a for a,b in T[t][2])>=350]
    if not c or random.random()<.35:continue
    c=random.sample(c,min(len(c),random.randint(1,5)));e=random.lognormvariate(0,1.6)
    w=[random.gammavariate(.8,1)+.02 for _ in c];w2=list(w)
    if len(c)>1 and random.random()<.25:random.shuffle(w2);ds.add(g)
    for t,a,b in zip(c,w,w2):
        L=sum(y-x for x,y in T[t][2]);use.append((t,e*a/sum(w)*L,e*b/sum(w2)*L))
    for t in c[1:]:
        if random.random()<.1:held.add(t)
pickle.dump((T,use),open('m.pkl','wb'))
with open('part.gtf','w') as o:
    for l in open('../ref/sub.gtf'):
        m=re.search('transcript_id "([^"]+)',l)
        if not(m and m[1] in held):o.write(l)
S=lambda s:{(T[t][0],a[1],b[0]) for t in s for a,b in zip(T[t][2],T[t][2][1:])}
nov=S(held)-S(set(T)-held);pickle.dump((S(set(T)-held),nov),open('junc.pkl','wb'))
print(len(use),'transcripts',len(ds),'genes with a splicing change',len(held),'held out',len(nov),'junctions only in held-out')
