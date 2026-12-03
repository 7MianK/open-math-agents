"""Finite checks in the proof for four consecutive geometric bases and their sum."""
from math import gcd
from collections import Counter

for d,c,p in [(243,2,13),(243,32,7)]:
    left={(d*d*pow(x,12,p)+c*c*pow(y,12,p))%p for x in range(p) for y in range(p) if x or y}
    right={pow(w,6,p) for w in range(p)}
    assert not left&right
    print('coefficients',d,c,'prime',p,'left',sorted(left),'right',sorted(right))
orders={p:1+sum((y*y-x**3+1)%p==0 for x in range(p) for y in range(p)) for p in (5,7)}
assert orders=={5:6,7:4}
assert all(((-a**4-6*a*a*b*b+3*b**4)%9) not in {x*x%9 for x in range(9)} for a in range(9) for b in range(9) if a%3 or b%3)
print('elliptic curve local data verified',orders)
def val(x,p):
    assert x>0
    v=0
    while x%p==0:v+=1;x//=p
    return v
n=0
for u in range(1,110):
    for v in range(u+1,110):
        if gcd(u,v)>1:continue
        shape=(u**3,u*u*v,u*v*v,v**3)
        f=sum(shape);L=u*u+v*v
        r=f**6-sum(x**6 for x in shape)
        assert r>0 and r%L==0
        assert (r//L+6*u**16)%L==0
        if u%2==v%2:
            assert r%8==4;continue
        assert gcd(L,r//L)==1
        if u*v%3:assert r%9 not in (0,1)
        for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109):
            if u*v%p==0:
                k=val(u*v,p)
                if (p,k)!=(2,1):assert val(r,p)==k+int(p in (2,3))
        n+=1
print('primitive positive parity-compatible controls',n)
