"""Certified p-adic disk refinement for simultaneous binary powers at small primes."""
from pathlib import Path
from functools import lru_cache
from math import comb
import sys,json
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'r9-free-ratio-descent'
sys.path.insert(0,str(OLD))
from lift import forms,poly
from descent_ratio import val

@lru_cache(None)
def okunit(u,k,p):
    if p==2:
        return k==3 or u%8==1
    if p==3 and k==3:
        return u%9 in (1,8)
    from math import gcd
    return pow(u%p,(p-1)//gcd(k,p-1),p)==1
def state(f,k,z,h,p):
    # On the disk z + p^h Z_p, compute the exact coefficient divisibility of the difference.
    a=sum(c*z**j for j,c in enumerate(f))
    inf=10**8
    v,u=val(a,p) if a else (inf,0)
    if not a:witness=True
    else:witness=(v%k==0 and okunit(u%(8 if p==2 else 9 if p==3 else p),k,p))
    cof=[sum(comb(i,j)*f[i]*z**(i-j) for i in range(j,len(f))) for j in range(1,len(f))]
    precision=min((h*j+val(c,p)[0] for j,c in enumerate(cof,1) if c),default=inf)
    if v>=precision:return None,witness
    if v%k:return False,witness
    need=3 if (p,k)==(2,2) else 2 if (p,k)==(3,3) else 1
    if precision-v>=need:return witness,witness
    # Cubic units mod 3 and square units mod 2 can be left unresolved.
    return None,witness
def local(fs,p,depth=20):
    n=0; mx=0
    def search(fs,z,h):
        nonlocal n,mx
        n+=1;mx=max(h,mx)
        statuses=[state(f,len(f)-1,z,h,p) for f in fs]
        if any(s is False for s,w in statuses):return False
        if all(w for s,w in statuses):return (z,h)
        if h==depth:return None
        pending=False
        for i in range(p):
            ans=search(fs,z+(p**h)*i,h+1)
            if ans is None:pending=True
            elif ans is not False:return ans
        return None if pending else False
    a=search([list(reversed(f)) for f in fs],0,0)
    if a is not False and a is not None:return ['point',*a,'finite']
    b=search(fs,0,1)
    if b is not False and b is not None:return ['point',*b,'infinite']
    return ['unresolved' if a is None or b is None else 'empty',n,mx]
def records():
    for l in map(json.loads,(OLD/'lifts.jsonl').read_text().splitlines()):
        if not l['F']:continue
        f,u,v=l['F'],l['U'],l['V']
        r=json.loads((OLD/f'case-{f}-{u}-{v}.json').read_text())
        for o in l['lifts']:
            if 'empty' not in o:yield r,o['rep'],forms(r,o['rep'])
if __name__=='__main__':
    from sympy import primerange
    out=[]
    for r,j,fs in records():
        found=False
        for p in primerange(2,45):
            ans=local(fs,p)
            if ans[0]!='point':print(r['F'],r['U'],r['V'],j,p,ans,flush=True)
            if ans[0]=='empty':
                out.append([r['F'],r['U'],r['V'],j,p,ans]);found=True;break
    print('empty',len(out),flush=True)
    (HERE/'local-small.json').write_text(json.dumps(out)+'\n')
