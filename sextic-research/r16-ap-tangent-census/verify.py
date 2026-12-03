"""Verify both reported exceptions and local certificates for (57,73,89)."""
from collections import Counter
from pathlib import Path
from math import gcd, isqrt
from itertools import combinations
import json
import sympy as S
from census import makeforms
from locus import squareclass

rows=[json.loads(row) for row in Path('census100.jsonl').read_text().splitlines()]
pairs={(z,d) for z in range(2,101) for d in range(1,z) if gcd(z,d)==1}
assert {(z,d)for z,d,_ in rows}==pairs and len(rows)==len(pairs)==3043
remaining=[(z,d,j)for z,d,arr in rows for j,outcome in enumerate(arr)if outcome is None]
assert remaining==[(4,1,2),(73,16,1)]
print("3043 seeds; remaining signs",remaining)

data=json.loads(Path('last-local.json').read_text())
b=data['b'];positive=data['positive'];q=sum(i**6 for i in b)
assert b==[73,89,57] and positive==0 and q==682611964499 and q%24==11
assert all(q%j for j in range(2,isqrt(q)+1))
P=[i*i for i in b]; V=[i**3 for i in P]
Q=[P[i]*(V[(i+1)%3]-V[(i+2)%3])%q for i in range(3)]
assert sum(v**3 for v in Q)%q==0 and sum(v*p*p for v,p in zip(Q,P))%q==0
assert (P[0]*Q[1]-P[1]*Q[0])%q
chi=lambda n:pow(n%q,(q-1)//2,q)
F,A,B=1,-Q[1]*pow(Q[0],-1,q)%q,-Q[2]*pow(Q[0],-1,q)%q
assert chi(A)==chi(B)==1 and chi(1-A)==chi(1-B)==q-1
print("q, third tangent intersection, normalized squares",q,Q,[F,A,B],"both difference characters −1")

_,order,gs=makeforms(73,16)
G=[[v*(1 if i==3 or order[i]==1 else -1) for v in g] for i,g in enumerate(gs)]
assert G==data['forms']
x=S.symbols('x');polys=[S.Poly.from_list(g,x)for g in G]
assert all(p.is_irreducible and p.degree()==3 for p in polys)
discs=[abs(int(p.discriminant())) for p in polys]+[abs(int(p.resultant(r)))for p,r in combinations(polys,2)]
primes={2}
for disc,factors in zip(discs,data['parts'],strict=True):
    fac={int(p):e for p,e in factors.items()}
    assert all(p<2**64 and S.isprime(p) for p in fac)
    assert S.prod(p**e for p,e in fac.items())==disc!=0
    primes.update(fac)
assert sorted(primes)==data['bad']
def forms_at(P):
    e,f=P
    return [((a*e+b*f)*e+c*f*f)*e+d*f**3 for a,b,c,d in G]
def check(w,p):
    v=forms_at(w)
    assert all(a and squareclass(a,p)==squareclass(v[3],p) for a in v)
assert all(a*forms_at(data['real'])[3]>0 for a in forms_at(data['real']))
ws={int(p):loc for p,loc in data['small'].items()}
ws.update({int(p):loc[0] for p,loc in data['local'].items()})
assert set(ws)==set(S.primerange(2,1200))|primes
for p,w in ws.items():check(w,p)
print(f"All {len(ws)} explicit nonarchimedean witnesses and the real witness verified; all four cubics irreducible.")
