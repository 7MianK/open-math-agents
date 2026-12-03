"""Benchmark both executables one at a time; reject any per-RHS difference."""
import argparse, json, os, subprocess, time
from pathlib import Path
base = Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('first',type=int);parser.add_argument('last',type=int)
a=parser.parse_args();label=f'{a.first}-{a.last}'; data={};logs={}
for name,binary in [('new',base/'search'),('baseline',base/'baseline')]:
    dst=base/f'{name}-{label}.txt'
    with dst.open('w') as out:
        start=time.monotonic();child=subprocess.Popen([binary,str(a.first),str(a.last)],stdout=out)
        _,code,usage=os.wait4(child.pid,0);elapsed=time.monotonic()-start
        child.returncode=os.waitstatus_to_exitcode(code)
        if child.returncode:raise RuntimeError((name,child.returncode))
    rows=dst.read_text().splitlines();assert rows[-1].startswith('complete seconds=');logs[name]=rows[1:-1]
    data[name]={'wall_seconds':round(elapsed,3),'user_seconds':round(usage.ru_utime,3),'system_seconds':round(usage.ru_stime,3),'peak_rss_kib':usage.ru_maxrss}
    print(name,data[name],flush=True)
assert logs['new']==logs['baseline'] and len(logs['new'])==a.last-a.first+1
cs=[0]*5
for f,line in enumerate(logs['new'],a.first):
    hdr,middle,parts,*counts=line.split();assert hdr==f'f={f}' and middle=='NONE' and parts=='partitions' and len(counts)==5
    for k,n in enumerate(counts):cs[k]+=int(n)
data['partition_totals']=cs;data['first']=a.first;data['last']=a.last;data['identical_rhs_lines']=len(logs['new']);(base/f'benchmark-{label}.json').write_text(json.dumps(data,indent=2)+'\n')
