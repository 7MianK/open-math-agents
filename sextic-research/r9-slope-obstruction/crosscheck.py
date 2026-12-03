"""Cross-check local criteria through direct normalized congruence enumeration."""
from itertools import product
from local import allowed

def enumeration(L,C,p,l,d,units6,square_sets,modulus):
    for k in range(-4,5):
        m=min(l+6*k,d)
        pos=L//(p**l)*p**(l+6*k-m)
        neg=C//(p**d)*p**(d-m)
        if any((pos*r-neg)%modulus in square_sets[m%2] for r in units6):
            return True
    return False

count=0
for p,exp in [(2,6),(3,4),(5,2),(7,2),(11,2),(13,2),(17,2)]:
    modulus=p**exp
    units6={pow(z,6,modulus) for z in range(modulus) if z%p}
    square_sets=[{c*z*z%modulus for z in range(modulus)} for c in (1,p)]
    ulist=[z for z in range(1,{2:8,3:9}.get(p,p)) if z%p]
    for l,d,u,v in product(range(7),range(7),ulist,ulist):
        L,C=u*p**l,v*p**d
        assert enumeration(L,C,p,l,d,units6,square_sets,modulus)==allowed(L,C,p),(p,L,C)
        count+=1
print('Direct normalized congruence cross-checks:',count)
