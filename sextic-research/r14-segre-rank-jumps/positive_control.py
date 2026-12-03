"""Plant an actual rational square-lift and check all three distinguished reduction branches."""
from group_sieve import *
from fractions import Fraction as Q
from sympy import factorint
from math import prod
X,W,Z=11,7,13
S= -X**6*pow(W,-6,Z**6) % Z**6
assert (X**6+S*W**6)%Z**6==0
T=(X**6+S*W**6)//Z**6
c=prod(p**(e//3) for p,e in factorint(S*T).items());k=S*T//c**3
P=[Q(4*k*c*W**2*Z**2,X**4),Q(4*k*(T*Z**6+S*W**6),X**6)]
assert P[1]**2==P[0]**3+16*k*k
counts={}
for p in primerange(5,201):
    if (k*S*T)%p==0:continue
    U=reduce([(q.numerator,q.denominator) for q in P],p);adm=images(p,k,c,S,T)
    assert U in adm
    sq=[0]*p
    for y in range(p):sq[y*y%p]+=1
    n=1+sum(sq[(x**3+16*k*k)%p] for x in range(p));d=n//gcd(n,24)
    assert times(d,U,p) in {times(d,R,p) for R in adm}
    counts[p]=[n,len(adm)]
assert all(p in counts for p in (7,11,13))
(ROOT/'positive-control.json').write_text(json.dumps(dict(X=X,W=W,Z=Z,S=S,T=T,k=k,c=c,places=counts),separators=(',',':'))+'\n')
print(len(counts),'good primes. Covers W=0 at 7, X=0 at 11 and Z=0 at 13.')
