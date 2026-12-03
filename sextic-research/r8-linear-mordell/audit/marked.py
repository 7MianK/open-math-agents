"""Exact necessary local classes of H=(F^6-A^6-B^6)/F^6 for points nP."""
from math import gcd
from valuation_bounds import valuation

MODELS={2:(2,2,1,8),3:(12,1,1,9),7:(10,2,2,7)}

def local(n,p):
    n=abs(n)
    if n<=1 or n%2==0:return None
    # Choose the representative of +/-P in the appropriate formal neighborhood.
    period={2:4,3:12,7:10}[p]
    eps=next((s for s in (1,-1) if (n-s)%period==0),None)
    if eps is None:return None
    m,v0,u0,mod=MODELS[p]
    k=(n-eps)//m
    vk=valuation(k,p)
    vt=v0+vk
    if (p==2 and vt<4) or (p==3 and vt<4) or (p==7 and vt<6):
        return None
    v36=valuation(36,p)
    unit=-(36//p**v36)*eps*(k//p**vk)*u0
    # The quadratic coefficient of x(eps P+R) changes its unit at 2 only here.
    if p==2 and vt==4:unit*=5
    return (v36+vt,unit%mod)

def matches(n,sigma=None):
    for p,(_m,_v,_u,mod) in MODELS.items():
        data=local(n,p)
        if data is None:return False
        e,u=data
        if sigma is not None:
            v=valuation(sigma,p)
            if (e-v)%6 or (sigma//p**v)%mod!=u:return False
        elif p==2:
            if not (e%6==0 and u in (1,3) or e%6==1 and u%4==1):return False
        elif p==3:
            if not (e%6==0 and u in (1,2) or e%6==1 and u%3==1):return False
        elif e%6!=0 or u not in (1,2,3):return False
    return True

def check_branch(n,sigma,a,b):
    if not matches(n,sigma):return False
    # Small-ratio class is H/6 at the three marked primes.
    for p,(_m,_v,_u,mod) in MODELS.items():
        e,u=local(n,p);f=valuation(6,p)
        u=u*pow(6//p**f,-1,mod)%mod
        va,vb=valuation(a,p),valuation(b,p)
        ab=(a//p**va)*pow(b//p**vb,-1,mod)%mod
        if not (((e-f-va+vb)%6==0 and u==ab)
                or ((e-f-vb+va)%6==0 and u==pow(ab,-1,mod))):
            return False
    return True

def matches223(n,sigma=None):
    n=abs(n)
    eps=next((s for s in (1,-1) if (n-s)%54==0),None)
    if eps is None or n<=1:return False
    k=(n-eps)//54
    v=valuation(k,223)
    if (v+1)%6:return False
    if sigma is None:return True
    assert sigma%223
    hu=(-36*eps*152*(k//223**v))%223
    return pow(hu*pow(sigma,-1,223)%223,37,223)==1
