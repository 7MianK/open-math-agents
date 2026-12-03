"""Certified principal ideal obstruction on the 112 surviving cube slope fibres."""
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from math import gcd,prod
import json,subprocess
from sympy import factorint

HERE=Path(__file__).resolve().parent
GP=shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp'
N=131944506981915861938433
SEED_PRIMES=(3,103,13033379,32762407735103)

def slopes():
    return [(a,b) for a,b,k in map(json.loads,(HERE.parent/'r9-slope-map'/'first-1m.jsonl').read_text().splitlines()) if k is None]

def val(x,p):
    k=0
    while x%p==0:
        x//=p;k+=1
    return k,x

def gp(cmd):
    r=subprocess.run([GP,'-fq','-s','64M'],input=cmd,text=True,capture_output=True,check=True,timeout=150)
    if r.stderr.strip():raise RuntimeError(r.stderr)
    return [json.loads(line) for line in r.stdout.strip().splitlines()]

def test(row):
    a,b=row
    c=a*a+2*b*b
    l=2*N*b*b
    fc=factorint(c)
    d=prod(int(p)for p,e in fc.items()if e%2)
    primes=sorted(set([2,*SEED_PRIMES,*map(int,fc),*map(int,factorint(b))]))
    cmd=f'K=bnfinit(x^2+{d});G=K.cyc;print(G);P={primes};for(i=1,#P,p=P[i];f=idealprimedec(K,p)[1];print([p,f.e,f.f,Vec(bnfisprincipal(K,f,0))]));'
    data=gp(cmd)
    cyc,*parts=data
    mods=[gcd(6,t) for t in cyc]
    zero=(0,)*len(mods)
    variants=[{zero},{zero}]
    packet=[]
    for p,e,f,g in parts:
        nu,ell=val(l,p)
        delta,_=val(c,p)
        if f==2:continue
        if e==2:
            simple=sharp={nu}
        else:
            assert delta%2==0
            twice_kappa=2*(p==2)+delta
            simple={nu-twice_kappa,twice_kappa-nu}
            sharp=set(simple)
            if nu%2==0:
                simple.add(0)
                # If the valuations on the two conjugates coincide below
                # kappa, their two unit parts agree mod an odd p.
                if p==2 or (nu-twice_kappa)%6==0 or pow(ell%p,(p-1)//2,p)==1:
                    sharp.add(0)
        weight=[(z,m)for z,m in zip(g,mods)]
        for i,choices in enumerate((simple,sharp)):
            variants[i]={tuple((v+u*z)%m for v,(z,m) in zip(s,weight))
                for s in variants[i]for u in choices}
        packet.append([p,e,f,g,sorted(simple),sorted(sharp)])
    failures=[zero not in states for states in variants]
    out=dict(a=a,b=b,d=d,cyc=cyc,excluded=failures)
    if any(failures):
        assert gp(f'K=bnfinit(x^2+{d});print(bnfcertify(K));')==[1]
        out.update(certified=True,packet=packet)
    return out

if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=2)as pool:
        for row in pool.map(test,slopes()):
            print(json.dumps(row,separators=(',',':')),flush=True)
