"""Construct exact sixth-power classes from two bounded ratios, retaining admissible local data."""
from math import gcd,prod,isqrt
from sympy import primerange
from pathlib import Path
from functools import cache
from itertools import product
import subprocess,json,sys
ROOT=Path(__file__).resolve().parent
GP='/tmp/sextic-pari/usr/bin/gp'
def gp(commands):
    r=subprocess.run([GP,'-fq','-s','180M'],input='\n'.join(commands)+'\n',text=True,capture_output=True,check=True)
    assert not r.stderr,r.stderr
    return [json.loads(t) for t in r.stdout.splitlines()]
def factors(items):
    vals=sorted(set(items))
    xx=gp([f'm=factor({n});print([Vec(m[,1]~),Vec(m[,2]~)]);' for n in vals])
    out={n:dict(zip(*q)) for n,q in zip(vals,xx,strict=True)}
    assert all(prod(p**e for p,e in f.items())==n for n,f in out.items())
    ps=sorted({p for f in out.values() for p in f})
    assert all(x==1 for x in gp([f'print(vecmin(apply(isprime,{ps[i:i+500]})));' for i in range(0,len(ps),500)]))
    return out
def signature(n,p,m):
    e=0
    while n%p==0:n//=p;e+=1
    return e%6,n%m
def wild(n):
    return tuple(signature(n,p,m) for p,m in [(2,8),(3,9),(7,7)])
def wildok(d,s):
    for (de,du),(se,su),m,uv in zip(d,s,(8,9,7),((1,),(1,2),(1,2))):
        e=(de-se)%6; u=du*pow(su,-1,m)%m
        if m==8 and e==1:
            if u not in (1,5):return False
        elif e!=0 or u not in uv:return False
    return True
def prepare(hf,ha):
    ctrl=gcd
    ds=[(f,e,f**6-e**6) for f in range(2,hf+1) if gcd(f,42)==1 for e in range(1,f) if gcd(f,e)==1]
    s0=[(a,b,a**6+b**6) for b in range(1,ha+1) for a in range(1,b+1) if gcd(a,b)==1]
    fs=factors([n for f,e,n in ds]+[n for a,b,n in s0])
    ds=[(f,e,n) for f,e,n in ds if all((v%6==0 if p%4==3 else (v%6<3 if p==2 else True)) for p,v in fs[n].items())]
    masks=[]
    for p in primerange(11,398):
        if p%4!=3:continue
        s={pow(i,6,p) for i in range(p)}; sums={(i+j)%p for i,j in product(s,repeat=2)}-{0}
        if len(sums)<p-1:masks.append((int(p),sums))
    wsets={wild(d) for _,_,d in ds};sob={wild(s) for _,_,s in s0};ok={(d,s) for d in wsets for s in sob if wildok(d,s)}
    bins={d:[(a,b,s) for a,b,s in s0 if (d,wild(s)) in ok] for d in wsets}
    res=[];seen=set()
    for f,e,d in ds:
        w=wild(d)
        for a,b,s in bins[w]:
            if any(d%p and d*pow(s,-1,p)%p not in adm for p,adm in masks):continue
            # For an inert p, p divides d to a multiple of 6, and never divides s.
            if any(w%6 and p%4==3 for p,w in fs[s].items()):raise ValueError
            fac={p:(fs[d].get(p,0)-fs[s].get(p,0))%6 for p in fs[d].keys()|fs[s].keys()}
            fac={p:e for p,e in fac.items() if e}
            k=prod(p**j for p,j in fac.items())
            if k in seen:continue
            seen.add(k)
            roots=prod(gcd(6,p-1) for p in fac if p!=2)
            res.append([f,e,a,b,k,sorted(fac.items()),roots])
    res.sort(key=lambda r:(r[6],r[4]))
    (ROOT/'models.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
    print('eligible residues',len(ds),'ratios',len(s0),'local models',len(res),'good masks',[p for p,_ in masks],flush=True)
if __name__=='__main__':prepare(*map(int,sys.argv[1:]))
