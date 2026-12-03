"""All rejected rows get either a single congruence or a valuation obstruction."""
from collections import Counter
from functools import lru_cache
import json,math,sys
from pathlib import Path
from sympy import factorint,primerange
from coupled import data,ramified
from masks import root_count

N,qs,es=data()[0]
def exceptional(a,b):
    for val,k,expression in ((b,3,'den'),(a*a+b*b,3,'sum'),(a*a+2*b*b,2,'disc')):
        for p,e in factorint(val).items():
            p=int(p)
            if e%k==0 or (6*N)%p==0:continue
            d=N*pow(2,-1,p)%p
            if not root_count(d,p,6 if expression=='den' else k):
                return [expression,p]
    return None

@lru_cache(maxsize=5000)
def env(p):
    cubes={pow(x,3,p) for x in range(p)}
    rhs={N*pow(x,6,p)%p for x in range(p)}
    return cubes,rhs
def small(a,b,p):
    if root_count(N*pow(2,-1,p),p,6):return True
    if b%p==0:return True  # only use the valuation check for this case
    s=a*pow(b,-1,p)%p
    cubes,rhs=env(p)
    return any((s-u)%p in cubes and (1+u*u+(s-u)**2)%p in rhs for u in cubes)

def run(path,out):
    rows=[tuple(map(int,row.split())) for row in path.read_text().splitlines()]
    log=[]
    for a,b in rows:
        reason=next((['ramified',p] for p,e in zip(qs,es) if p>3 and e%6 and not ramified(a,b,p)),None)
        if reason is None:reason=exceptional(a,b)
        if reason is None:reason=next((['good',p] for p in primerange(503,8501) if not small(a,b,p)),None)
        log.append([a,b,reason])
    out.write_text(''.join(json.dumps(x)+'\n' for x in log))
    print(Counter(str(r[2][0]) if r[2] else 'survives' for r in log))
    print([r[:2] for r in log if not r[2]])
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
