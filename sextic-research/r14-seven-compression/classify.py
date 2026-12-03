"""All local tests for repacking four known sextics into two arbitrary rational ones."""
from pathlib import Path
from math import gcd,prod
from functools import lru_cache
from collections import Counter
from itertools import combinations
from sympy import primerange,factorint
import json,sys
from sources import data,root
@lru_cache(None)
def allowed(m):
    a={pow(i,6,m) for i in range(m)}
    return {(x+y)%m for x in a for y in a}
def splitval(n,p):
    v=0
    while n%p==0:n//=p;v+=1
    return v,n
small=[int(q) for q in primerange(7,401) if q%4==3]
trial=[int(q) for q in primerange(401,12000) if q%4==3]
def partial(k):
    v,n=splitval(k,2)
    if not ((v%6==0 and n%8==1) or (v%6==1 and n%4==1)):return 2
    v,n=splitval(k,3)
    if v%6 or n%9 not in (1,2):return 3
    for q in small:
        v,n=splitval(k,q)
        if v%6 or n%q not in allowed(q):return q
    for q in trial:
        if k%q==0 and splitval(k,q)[0]%6:return q
    return 0
def classify(path):
    rows=list(data(path));sources={};count=Counter();local=[];cache={}
    for i,(f,aa) in enumerate(rows):
        for jj in combinations(range(7),4):
            a=[aa[j] for j in jj];g=gcd(*a);k=sum((x//g)**6 for x in a)
            if k not in cache:
                fail=partial(k);fac=None
                if not fail:
                    fac={int(p):int(e) for p,e in factorint(k).items()}
                    fail=next((p for p,e in fac.items() if p%4==3 and e%6),0)
                cache[k]=(fail,fac)
            fail,fac=cache[k]
            if fail:count[str(fail)]+=1;continue
            n=prod(p**(e%6) for p,e in fac.items())
            nf=[(p,e%6) for p,e in sorted(fac.items()) if e%6]
            sources.setdefault(n,[nf,[]])[1].append([i,f,jj,g])
    from pathlib import Path
    import shutil
    lib=str(root.parent/'r13-free-pair')
    if lib not in sys.path:sys.path.insert(0,lib)
    import descent
    ps={p for fail,fs in cache.values() if fs is not None for p in fs}
    descent.certify_primes(shutil.which('gp') or '/tmp/sextic-pari/usr/bin/gp',ps)
    print('trial and full factor primes certified',len(ps),flush=True)
    for n,(nf,reps) in sorted(sources.items()):local.append([n,nf,reps])
    (root/'everywhere.json').write_text(json.dumps(local,separators=(',',':'))+'\n')
    print('source identities',len(rows),'positional quartets',35*len(rows),'distinct normalized raw gaps',len(cache),'locally soluble incidences',sum(len(r[2]) for r in local),'locally soluble sixth-classes',len(local))
    print('local elimination counts',sorted(count.items(),key=lambda i:-i[1])[:22])
if __name__=='__main__':classify(Path(sys.argv[1]))
