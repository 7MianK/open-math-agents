"""Independent exact verification of the finite- and exceptional-prime certificates."""
from fractions import Fraction
from functools import cache
from math import gcd
from pathlib import Path
import json
from collections import Counter
from sympy import isprime
from fibres import ROOT,inputs
from bad import bad_prime
from fibres import obstruct

def ordp(a,p):
    if a==0:return float('inf')
    v=0
    while a%p==0:v+=1;a//=p
    return v

def cube(r,p):
    return r%p==0 or pow(r%p,(p-1)//gcd(3,p-1),p)==1

@cache
def six(p):
    return tuple({pow(h,6,p) for h in range(p)})

def check_good(c,d,t,p):
    assert isprime(p) and (6*d*t)%p and not cube(2*t*pow(d,-1,p),p)
    u=pow(2*t,-1,p)
    for h in six(p):
        r=(c+d*h)*u%p
        # r ± T/2 are z^3 and w^3.
        delta=t*pow(2,-1,p)%p
        assert not (cube(r+delta,p) and cube(r-delta,p))

def check_gap(c,d,t,p):
    assert isprime(p) and p%4==3 and d%p and ordp(t,p)%3 in (1,2)
    assert (c-d)%p==0

@cache
def power_table(p,deg,exact_depth):
    mod=p**exact_depth
    return {pow(a,deg,mod) for a in range(mod) if a%p}

def numerator_table(a,p,deg,k):
    m=p**k;v=ordp(a,p);unit=a//p**v
    ans={0}
    for s in range(k):
        if (s-v)%deg:continue
        # All unit residues, at full working precision, form an exact set.
        mod=p**(k-s)
        ans.update(p**s*(unit*z%mod) for z in power_table(p,deg,k-s))
    return ans

def check_wild(c,d,t,p,k):
    assert isprime(p);m=p**k
    a=2*t;b=t*t-c;v=ordp(a,p)
    unit_a=a//p**v;vd=ordp(d,p);unit_d=d//p**vd
    kc=2*ordp(3,p)+1
    assert (v-vd)%3 or unit_a*pow(unit_d,-1,p**kc)%(p**kc) not in power_table(p,3,kc)
    cubes={x**3%m for x in range(m)}
    cap=max(0,int((v-ordp(b,p)+2*ordp(6,p))//3)) if b else 0
    for j in range(cap+1):
        scale=p**(3*j)
        sixes=numerator_table(d*scale,p,6,k)
        hs=cubes if not j else power_table(p,3,k)
        assert all((h+scale*t)%m not in cubes or (a*h+scale*b)%m not in sixes for h in hs)

def controls():
    # Equal representations of 1729 as a sum of two positive cubes.
    z,w,s=60,-5,Fraction(1,2)
    f,e=50,-45;t=f**3-e**3
    d=2*t*(w**3-e**3)/(1+s**6);c=d+f**6-e**6
    assert c.denominator==d.denominator==1
    tests=[(int(c),int(d),t,Fraction(z),Fraction(w),s)]
    for p in (2,3,7,13):
        # Arbitrarily impose a genuine pole of order one at p.
        w=Fraction(1,p);z=Fraction(1+p**3,p);s=w
        t=z**3-w**3;c=1;d=(z**6-w**6-c)/s**6
        assert t.denominator==d.denominator==1
        tests.append((c,int(d),int(t),z,w,s))
    for c,d,t,z,w,s in tests:
        assert z**3-w**3==t and z**6-w**6==c+d*s**6 and s.denominator>1
        for p,k in ((2,8),(3,5),(5,3),(7,3),(13,2),(19,2)):
            assert not bad_prime(c,d,t,p,k)
        for p in (7,13,19,31,37,43):
            assert not obstruct(c,d,t,p)
    return len(tests)

def run():
    rows={tuple(row[:5]):row for row in inputs()}
    assert len(rows)==19692
    counts=Counter()
    for item in json.loads((ROOT/'obstructions.json').read_text()):
        *key,p=item;row=rows.pop(tuple(key));check_good(*row[-3:],p);counts['good']+=1
    for item in json.loads((ROOT/'bad-obstructions.json').read_text()):
        key=item[:5]; kind=item[5]; row=rows.pop(tuple(key))
        if kind=='gap':check_gap(*row[-3:],item[6])
        else:assert kind=='valuation';check_wild(*row[-3:],*item[6:])
        counts[kind]+=1
    assert sorted(key[0] for key in rows)==[196,304,510]
    assert {tuple(row[:5]) for row in json.loads((ROOT/'open-bad.json').read_text())}==set(rows)
    print('exact finite-place certificates',dict(counts),'remaining elliptic cases',sorted(k[0] for k in rows))
    print('genuine nonintegral positive controls',controls())
if __name__=='__main__':run()
