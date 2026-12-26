#!/usr/bin/env python3
"""Run a command; record wall/CPU, peak simultaneous tree RSS+PSS, peak live scratch bytes, cumulative I/O.

usage: measure.py --json OUT --label L [--scratch DIR ...] -- cmd ...
Limits: memory and scratch are sampled (default every 50 ms) so shorter spikes are
missed; RSS counts shared pages once per process, PSS (sampled every 5th tick) does not.
wchar/rchar are syscall-level bytes, i.e. they include page-cache hits.
"""
import argparse, json, os, resource, subprocess, sys, time, threading

def tree(root):
    kids = {}
    for p in os.listdir('/proc'):
        if p.isdigit():
            try:
                with open('/proc/%s/stat' % p) as f: s = f.read()
                kids.setdefault(int(s[s.rindex(')') + 2:].split()[1]), []).append(int(p))
            except OSError: pass
    out, st = [], [root]
    while st:
        p = st.pop(); out.append(p); st += kids.get(p, [])
    return out

def rss(p):
    try:
        with open('/proc/%d/statm' % p) as f: return int(f.read().split()[1]) * 4096
    except (OSError, IndexError): return 0

def pss(p):
    try:
        with open('/proc/%d/smaps_rollup' % p) as f:
            for l in f:
                if l.startswith('Pss:'): return int(l.split()[1]) * 1024
    except OSError: pass
    return 0

def du(dirs):
    t = 0
    for d in dirs:
        for r, _, fs in os.walk(d):
            for f in fs:
                try: t += os.lstat(os.path.join(r, f)).st_size
                except OSError: pass
    return t

def main():
    i = sys.argv.index('--'); cmd = sys.argv[i + 1:]
    ap = argparse.ArgumentParser(); ap.add_argument('--json', required=True); ap.add_argument('--label', default='')
    ap.add_argument('--scratch', nargs='*', default=[]); ap.add_argument('--log', default=None); ap.add_argument('--interval', type=float, default=.05)
    a = ap.parse_args(sys.argv[1:i])
    log = open(a.log, 'w') if a.log else subprocess.DEVNULL
    base = du(a.scratch); c0 = resource.getrusage(resource.RUSAGE_CHILDREN); t0 = time.time()
    p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT if a.log else None)
    pk = dict(rss=0, pss=0, scratch=0); io = {}; n = 0
    while p.poll() is None:
        t = tree(p.pid); pk['rss'] = max(pk['rss'], sum(map(rss, t)))
        if n % 5 == 0:
            pk['pss'] = max(pk['pss'], sum(map(pss, t))); pk['scratch'] = max(pk['scratch'], du(a.scratch) - base)
        try:
            with open('/proc/%d/io' % p.pid) as f:
                for l in f: k, v = l.split(':'); io[k] = max(io.get(k, 0), int(v))
        except OSError: pass
        n += 1; time.sleep(a.interval)
    wall = time.time() - t0; c1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    r = dict(label=a.label, rc=p.returncode, wall=round(wall, 3), user=round(c1.ru_utime - c0.ru_utime, 3), sys=round(c1.ru_stime - c0.ru_stime, 3),
             peak_rss_mb=round(pk['rss'] / 1e6, 1), peak_pss_mb=round(pk['pss'] / 1e6, 1), peak_scratch_mb=round(pk['scratch'] / 1e6, 2),
             end_bytes_mb=round((du(a.scratch) - base) / 1e6, 2), rchar_mb=round(io.get('rchar', 0) / 1e6, 1), wchar_mb=round(io.get('wchar', 0) / 1e6, 1), samples=n, cmd=cmd)
    open(a.json, 'a').write(json.dumps(r) + '\n')
    print(' '.join('%s=%s' % (k, v) for k, v in r.items() if k != 'cmd')); sys.exit(p.returncode)
main()
