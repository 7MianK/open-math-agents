"""Conservative local obstructions on the affine and pole charts for a cubic seed."""
from functools import cache
from math import gcd
def split(n,p):
    v=0
    assert n
    while n%p==0:v+=1;n//=p
    return v,n

@cache
def residues(q,n):
    return {pow(u,n,q) for u in range(q)}

def cubic_nonunit_test(n,p):
    v,u=split(n,p)
    precision=9 if p==3 else p
    return v%3!=0 or u%precision not in residues(precision,3)

def necessary(value,v,prime,precision,exponent):
    r=value%(prime**precision)
    if not r:return True
    w,unit=split(r,prime)
    return (w+v)%exponent==0 and unit in residues(prime**(precision-w),exponent)

def obstruct(S,P,p,k):
    if not cubic_nonunit_test(2*S,p):return False
    mod=p**k; cs=residues(mod,3); ss=residues(mod,6)
    if any((u+S)%mod in cs and (2*S*u+2*P)%mod in ss for u in cs):return False
    # Write U^{-1}=p^j w. Test every unit w modulo p^k at the finite
    # valuation levels, and cut off the tail using the local cube class of 2S.
    s=split(2*S,p)[0]; v=split(2*P,p)[0]; threshold=2 if p==3 else 1
    j=1
    while v+3*j<s+threshold:
        h=p**(3*j)
        for w in range(1,mod):
            if w%p==0:continue
            w3=pow(w,3,mod)
            if (1+S*h*w3)%mod not in cs:continue
            value=2*w3*(S+P*h*w3)
            if necessary(value,3*j,p,k,6):return False
        j+=1
    return True
