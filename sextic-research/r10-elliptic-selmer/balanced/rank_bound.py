"""Certified direct-quotient rank for t^6+u^6+(t+u)^6 families, recording per-row progress."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
import re
import subprocess
import sys
from pathlib import Path
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent))
from sieve import GP
from scan import inputs


def datasets():
    out={n:dict(source='balanced',seed=[A,B]) for A,B,n,_ in inputs()}
    for prefix in ('free-100k','free-400k'):
        name=H.parent.parent/'r11-free-reverse'/(prefix+'-s3.jsonl')
        for line in name.read_text().splitlines():
            row=json.loads(line)
            if 'exclude' not in row:out[row['K']]=dict(source=prefix,seed=row['Q'])
    return out


def one(item):
    n,meta=item
    gp=f'n={n};k=32*n;E=ellinit([0,15*k,0,15*k^2,33*k^3]);T=ellrankinit(E);L=ellrank(T);f=factor(n);pr=0;for(i=1,matsize(f)[1],if(f[i,2]%2 && 66%f[i,1] && isprime(f[i,1]),pr=f[i,1];break));print([T[3][1].disc,bnfcertify(T[3][1]),pr,L]);\n'
    try:
        p=subprocess.run([GP,'-fq','-s','144M'],text=True,input=gp,capture_output=True,timeout=18)
    except subprocess.TimeoutExpired:return dict(N=n,**meta,status='timeout')
    if p.returncode or p.stderr:return dict(N=n,**meta,status='error',error=p.stderr[:300])
    safe=re.sub(r'(?<![\w"/])(-?\d+/\d+)(?![\w"/])',r'"\1"',p.stdout)
    disc,cert,prime,(lo,hi,sha,points)=json.loads(safe)
    assert (disc,cert)==(-1188,1)
    if prime:
        t=n;e=0
        while t%prime==0:e+=1;t//=prime
        assert e%2 and 66%prime
    return dict(N=n,**meta,odd_prime=prime,rank=[lo,hi],cassels=sha,points=points,excluded_by_rank=bool(prime and hi<2))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--prefix',default='');args=ap.parse_args()
    fin=H/'ranks.jsonl'
    old={r['N']:r for l in (fin.read_text().splitlines() if fin.exists() else []) if (r:=json.loads(l))}
    cases=datasets()
    missing=[v for v in cases.items() if v[0] not in old and v[1]['source'].startswith(args.prefix)]
    with ThreadPoolExecutor(max_workers=2) as exe, fin.open('a',buffering=1) as fp:
        for row in exe.map(one,missing):
            fp.write(json.dumps(row,separators=(',',':'))+'\n');old[row['N']]=row
    for src in ('balanced','free-100k','free-400k'):
        rows=[r for r in old.values() if r['source']==src]
        print(src,len(rows),'rank exclude',sum(r.get('excluded_by_rank',False) for r in rows),'explicit points',sum(bool(r.get('points')) for r in rows),'incomplete',sum('rank' not in r for r in rows))
if __name__=='__main__':main()
