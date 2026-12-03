"""Certify primitive p-adic mass for the six-variable diagonal form."""
from decimal import Decimal,localcontext,ROUND_CEILING,ROUND_FLOOR
from pathlib import Path
from math import isqrt
def primes(P):
    s=bytearray(b'\1')*(P+1);s[:2]=b'\0\0'
    for q in range(2,isqrt(P)+1):
        if s[q]:
            s[q*q::q]=b'\0'*len(s[q*q::q])
    return [q for q in range(5,P+1) if s[q]]

def direct(p):
    d=[1]+[0]*(p-1)
    for i in range(5):
        d=[sum(d[(r-pow(x,6,p))%p] for x in range(p)) for r in range(p)]
    return d[1],d[0]-1

pmax=100000
data=[tuple(map(int,l.split())) for l in Path('good-100000.txt').read_text().splitlines()]
assert [p for p,u,z in data]==primes(pmax)
for p,u,z in data:
    if p%3==2:assert (u,z)==(p**4+p*p,p**4-1)
    if p<=151:assert (u,z)==direct(p)
    # Smooth Fermat fourfold: primitive fourth Betti number 2,605.
    count=(p-1)*u+z
    assert abs(count-(p**5-1))<=2605*(p-1)*p*p
with localcontext() as ctx:
    ctx.prec=48
    ends=[]
    for mode in [ROUND_FLOOR,ROUND_CEILING]:
        ctx.rounding=mode
        prod=Decimal(5)/8*20/81
        for p,u,z in data:prod=prod*((p-1)*u+z)/(p**5)
        ends.append(prod)
    print('Finite product interval',*ends)
    # For each omitted prime |factor-1| <=2606/p^2. The sum over all
    # omitted integers is <=2606/pmax. Bound products by 1-s and 1/(1-s).
    error=Decimal(2606)/pmax
    ctx.rounding=ROUND_FLOOR;lower=ends[0]*(1-error)
    ctx.rounding=ROUND_CEILING;upper=ends[1]/(1-error)
    print('Infinite product interval',lower,upper)
    assert lower>Decimal('0.00715') and upper<Decimal('0.00755')
print('Checked all residue classes directly through 151, and the quadratic-form formula at every p = 5 mod 6.')
