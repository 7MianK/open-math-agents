"""Exact cyclotomic screens of taxicab collision shapes at arbitrary rational scale."""
from pathlib import Path
from math import gcd,prod,isqrt
from itertools import product
import argparse,json,subprocess,shutil
from ast import literal_eval

HERE=Path(__file__).resolve().parent

def load_tables():
    it=iter(map(int,(HERE.parent/'quartet-height-100/tables.txt').read_text().split())); count=next(it)
    get=lambda n:tuple(next(it) for _ in range(n))
    special=[[tuple(get(4) for _ in range(next(it))) for _ in range(6)] for _ in range(2)]
    tests=[]
    for _ in range(count):
        m,n,j=get(3); ids=get(m); allowed={get(4) for _ in range(j)}
        tests.append((m,ids,allowed))
    assert next(it,None) is None
    return special,tests

def factor_all(ks,gp):
    script=''.join(f'print(Vec(factor({k})[,1])," ",Vec(factor({k})[,2]));\n' for k in ks)
    r=subprocess.run([gp,'-fq'],input=script,text=True,capture_output=True,check=True);assert not r.stderr,r.stderr
    fs=[]
    for k,line in zip(ks,r.stdout.splitlines(),strict=True):
        a,b=line.split('] ');ds=dict(zip(literal_eval(a+']'),literal_eval(b),strict=True));assert prod(p**n for p,n in ds.items())==k;fs.append(ds)
    return fs

def screen(f,special,tests):
    variants=[]
    for p,e in f.items():
        if p>3 and e%6:
            z=p**(e%6);variants.append(tuple(tuple(z if j==i else 1 for j in range(4)) for i in range(4 if p%3==1 else 2)))
    seen=full=0;surv=[]
    for a,b in product(special[0][f.get(2,0)%6],special[1][f.get(3,0)%6]):
        base=tuple(x*y for x,y in zip(a,b))
        for rest in product(*variants):
            row=tuple(map(prod,zip(base,*rest)));m,n,c,d=row;seen+=1
            if isqrt(3*c*d)**2==3*c*d:continue
            for mod,ids,ok in tests:
                if (ids[m%mod],ids[n%mod],ids[c%mod],ids[d%mod]) not in ok:break
            else: full+=1;surv.append(row)
    return seen,full,surv

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--gp',default=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp');parser.add_argument('shapes',type=Path);args=parser.parse_args()
    t=load_tables();shapes=[tuple(map(int,s.split())) for s in args.shapes.read_text().splitlines()];ks=[sum(x**6 for x in s[:4]) for s in shapes];fs=factor_all(ks,args.gp)
    with (HERE/'sieve-results.jsonl').open('w') as dest:
        for s,k,f in zip(shapes,ks,fs,strict=True):
            a,b,c,d,z=s;assert z==a**3+b**3==c**3+d**3 and gcd(a,b,c,d)==1 and a<=b<d and c<=d
            assert all(sum(x%p!=0 for x in s[:4]) in (2,4) for p in [2,3,7]);assert isqrt(k)>0
            seen,full,surv=screen(f,*t)
            print(json.dumps({'shape':s[:4],'K':k,'factor':f,'allocations':seen,'survivors':surv},separators=(',',':')),file=dest)

if __name__=='__main__':main()
