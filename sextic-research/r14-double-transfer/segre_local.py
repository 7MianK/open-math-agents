"""Local parameter classes when s itself is the sum of two rational sixth powers."""
from index_local import test,ROOT
from math import gcd
from functools import cache
from sympy import primerange
import json
@cache
def classes(p,e):
    q=p**e
    if p%4==1:return {(x,1) for x in range(q)}|{(1,y) for y in range(0,q,p)}
    # At p=2 primitive sums have v=0 or 1; other inert p have v=0.
    Q=q*(2 if p==2 else 1)
    vals={pow(j,6,Q) for j in range(1,Q) if j%p}
    sums={((1+pow(t,6,Q))*u)%Q for t in range(Q) for u in vals}
    choices={(0,1),(1,0)}
    for r in sums:
        assert r
        v=0
        while r%p==0:v+=1;r//=p
        assert v==0 or (p==2 and v==1)
        for j in range(-e-1,e+1):
            d=v+6*j
            if 0<=d<e:choices.add((r*p**d%q,1))
            if -e<d<0:choices.add((1,p**(-d)*pow(r,-1,q)%q))
    return choices
def scan():
    sols=[]
    for line in (ROOT/'segre-indices.jsonl').read_text().splitlines():
        n,P=json.loads(line)
        tests=[(2,3),(3,2),(7,1),(2,5),(3,3),(7,2)]+[(int(p),1) for p in primerange(5,120) if p!=7]
        fail=next(([p,e] for p,e in tests if not classes(p,e)&set(test(P,p,e))),None)
        sols.append([n,fail])
    (ROOT/'segre-local.json').write_text(json.dumps(sols)+'\n');print(sols)
if __name__=='__main__':scan()
