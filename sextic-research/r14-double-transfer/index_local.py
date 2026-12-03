from pathlib import Path
from functools import cache
from itertools import product
from math import gcd
from sympy import primerange
import json
ROOT=Path(__file__).resolve().parent
@cache
def patterns(q,p):
    squares={a*a%q for a in range(q)}
    return squares
def test(pol,p,e):
    q=p**e;deg=max(map(len,pol))-1;sq=patterns(q,p)
    dirs=[(a,1) for a in range(q)]+[(1,b) for b in range(0,q,p)]
    good=[]
    for a,b in dirs:
        P=[sum(j*pow(a,i,q)*pow(b,deg-i,q) for i,j in enumerate(f))%q for f in pol]
        # If the polynomial vector has a base point mod p this test gives it a free pass:
        # no reduction can be inferred until the common p-adic valuation is removed.
        unit=next((v for v in P if v%p),None)
        if unit is None or all((v*pow(unit,-1,q))%q in sq for v in P):good.append((a,b))
    return good
def scan():
    rr=list(map(json.loads,(ROOT/'indices.jsonl').read_text().splitlines()))
    rows=[]
    for n,P in rr:
        if n in (0,1,-1):continue
        fail=None
        for p,e in [(2,3),(3,2)]+[(int(p),1) for p in primerange(5,180)]:
            if not test(P,p,e):fail=[p,e];break
        rows.append([n,max(map(len,P))-1,fail])
    (ROOT/'index-local.json').write_text(json.dumps(rows)+'\n')
    print(rows)
if __name__=='__main__':scan()
