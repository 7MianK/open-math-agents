"""One simultaneously necessary residue per prime for each nonzero Selmer class."""
from field_data import ROOT,cubic
from collections import defaultdict
import json
ns=16829761372931924273;roots=defaultdict(list)
for l in (ROOT/'labels45.jsonl').read_text().splitlines():
    m,p,ds,vals,r=json.loads(l);assert vals.count(0)==1 and ds[vals.index(0)]==1 and cubic(m,r,1)%p==0
    roots[m].append((p,r))
for m,vs in roots.items():
    (p,r),(q,s)=vs;assert p*q==ns
    w=r+p*((s-r)*pow(p,-1,q)%q)
    for scale in (1,m):print(45,m,ns,ns,w,scale)
# Cover a square plus a non-square denominator by exact planted elliptic points.
# For the latter choose a/b=5/(m*3^2), take k=b*C with square factors removed.
from sympy import factorint
for m,a,b,sc in [(2,1,4,1),(3,4,1,1),(2,5,18,2),(3,5,27,3)]:
    q=b*cubic(m,a,b);k=1
    for p,e in factorint(q).items():
        if e%2:k*=int(p)
    M=1
    # Any known modulus where b is invertible suffices for the solver control.
    for p in factorint(k):
        if p>3 and b%p:M*=int(p)
    r=a*pow(b,-1,M)%M
    print(3821,m,k,M,r,sc)
