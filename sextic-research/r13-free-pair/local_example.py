"""Check every small nonsplit place for the rank-one squareclass example."""
from math import isqrt
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
N=2*233**2
assert prime(233) and 233%4==1
covered=[]
for p in range(2,401):
    if not prime(p) or p>3 and p%4==1: continue
    m=16 if p==2 else 9 if p==3 else p
    points=[(a,b) for a in range(m) for b in range(a+1) if (a%p or b%p) and (pow(a,6,m)+pow(b,6,m)-N)%m==0]
    assert points,p
    covered.append([p,m,*points[0]])
print('N',N,'small local witnesses [p,modulus,a,b]',covered)
