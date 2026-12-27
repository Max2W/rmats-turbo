import sys,subprocess,resource,time,json
l=sys.argv[1];t=time.time();r=subprocess.call(['bash','-o','pipefail','-c',sys.argv[2]]);w=time.time()-t
u=resource.getrusage(resource.RUSAGE_CHILDREN)
print(json.dumps(dict(label=l,rc=r,wall=round(w,1),cpu=round(u.ru_utime+u.ru_stime,1),maxrss_mb=u.ru_maxrss//1024)),file=open('res.jsonl','a'))
