"""Classify the 437 genus-four quotients over all completions."""
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path
import json
from sympy import primerange

HERE=Path(__file__).resolve().parent
data=[json.loads(line) for line in (HERE.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]

def value(a,p):
    assert a
    e=0
    while not a%p:
        a//=p
        e+=1
    return e

def is_power(x,k,p):
    x=Fraction(x)
    if not x:return True
    a,b=x.numerator,x.denominator
    ea,eb=value(a,p),value(b,p)
    if (ea-eb)%k:return False
    a//=p**ea
    b//=p**eb
    if (p,k)==(2,2):return a*pow(b,-1,8)%8==1
    if (p,k)==(3,3):return a*pow(b,-1,9)%9 in (1,8)
    return pow(a*pow(b,-1,p)%p,(p-1)//gcd(k,p-1),p)==1

def insoluble(n,ps,es):
    for p,e in zip(ps,es):
        if p not in (2,3,11) and e%2 and not is_power(-33,2,p):
            return ['anisotropic conic',p]
    e2=value(n,2)
    if e2%6 not in (0,1) or (n//2**e2)%4!=1:
        return ['dyadic unit',2]
    # Here 3-adic valuations of D^2 and 33V^2 have different parity.
    e3=value(n,3)
    n3=n//3**(6*(e3//6))
    assert e3%6 in (0,1)
    for modulus in (3,243):
        sq={x*x%modulus for x in range(modulus)}
        twice_cb={2*x**3%modulus for x in range(modulus)}
        if all((2*n3-33*v2)%modulus not in sq or (n3-3*v2)%modulus not in twice_cb for v2 in sq):
            return ['simultaneous ternary residues',3,modulus]
    for p,e in zip(ps,es):
        if p>3 and p!=11 and e%6 in (2,4) and not is_power(-33,2,p):
            if not is_power(Fraction(n,3),2,p) or not is_power(-n,2,p):
                return ['anisotropic conic and cubic valuation',p]
    return None

def witness(n,p):
    if is_power(-33,2,p):
        return 'at infinity'
    for v in range(2500):
        if is_power(2*n-33*v*v,2,p) and is_power(Fraction(n-3*v*v,2),3,p):
            return v
    raise AssertionError(('need more local witnesses',n,p))

classification=[]
els=[]
counts=Counter()
for i,(n,ps,es) in enumerate(data):
    obstruction=insoluble(n,ps,es)
    if obstruction:
        classification.append([i,obstruction])
        counts[obstruction[0]]+=1
    else:
        places=set(primerange(2,65))|{p for p,e in zip(ps,es) if e%6}
        points={p:witness(n,p) for p in sorted(places)}
        els.append(i)
        classification.append([i,points])
assert els==[3,8,71,92,182,293,411,425]
assert sum(counts.values())==429
print('everywhere locally soluble rows',els)
print('local obstructions',dict(counts))
(HERE/'cyclic-local.jsonl').write_text(''.join(json.dumps(row)+'\n' for row in classification))
