#!/usr/bin/env python3
from pathlib import Path
from subprocess import run,TimeoutExpired
from shutil import which
from concurrent.futures import ThreadPoolExecutor
from math import prod
import json,sys,time
from sympy import factorint
ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'r9-slope-map'/'first-1m.jsonl'
N=131944506981915861938433
GP=which('gp') or '/tmp/sextic-pari/usr/bin/gp'
def rows():
    out=[]
    for line in SOURCE.read_text().splitlines():
        a,b,reason=json.loads(line)
        if reason is None:
            fac={int(q):int(e) for q,e in factorint(a*b**2).items()}
            c=prod(q**(e%3) for q,e in fac.items());h=prod(q**(e//3) for q,e in fac.items())
            assert a*b*b==c*h**3
            out.append((c,a,b,h))
    assert len(out)==len({r[0] for r in out})==112
    return sorted(out)
def rank(job):
    c,a,b,h=job
    t=time.monotonic()
    pr=f'E=ellinit([0,{-432*c*c}]); print(elltors(E)); print(ellrank(E,{EFFORT}));\n'
    try:
        p=run([GP,'-f','-q','-s','64M'],input=pr,text=True,capture_output=True,timeout=TIMEOUT)
        lines=p.stdout.splitlines()
        return dict(c=c,a=a,b=b,h=h,output=lines,stderr=p.stderr,wall=round(time.monotonic()-t,3))
    except TimeoutExpired as e:
        out=(e.stdout or b'')
        if isinstance(out,bytes):out=out.decode()
        return dict(c=c,a=a,b=b,h=h,output=out.splitlines(),status='timeout',wall=TIMEOUT)
if __name__=='__main__':
    TIMEOUT=int(sys.argv[1]) if len(sys.argv)>1 else 3
    thread_count=int(sys.argv[2]) if len(sys.argv)>2 else 4
    EFFORT=int(sys.argv[3]) if len(sys.argv)>3 else 0
    selected=rows()
    if len(sys.argv)>4 and sys.argv[4]=="local":
        local={(r["a"],r["b"]) for f in (ROOT.parent/"r9-slope-map").glob("everywhere-*-*.json") if (r:=json.loads(f.read_text()))}
        selected=[r for r in selected if (r[1],r[2]) in local]
    with ThreadPoolExecutor(max_workers=thread_count) as pool:
        for r in pool.map(rank,selected):print(json.dumps(r,separators=(',',':')),flush=True)
