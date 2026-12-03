"""Check the free-gap prime certificates independently and exercise both valuation branches."""
import json,sys
from fractions import Fraction
from functools import cache
from math import gcd,lcm
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from fibres import inputs
from bad import val
from sympy import isprime
from whole import check
from cyclic import mask
from search import add,positive_gap

@cache
def unitcubes(p,k):
    return {pow(x,3,p**k) for x in range(1,p**k) if x%p}

def possible(num,den,p,k):
    a=val(num,p);b=val(den,p)
    if a>=k:return True
    if (a-b)%3:return False
    precision=k-a
    mod=p**precision
    return (num//p**a*pow(den//p**b,-1,mod))%mod in unitcubes(p,precision)

@cache
def normvals(p,k,c,d):
    m=p**k;terms=set()
    pp={pow(i,6,m) for i in range(m)}
    uu={pow(i,6,m) for i in range(m) if i%p}
    for a in pp:
        for b in uu:
            terms.add((c*a+d*b)%m)
            terms.add((c*b+d*a)%m)
    return terms

def validate(row,p,k):
    _,_,_,_,_,cc,dd,c,d,t=row;m=p**k
    c//=p**(6*min(val(x,p) for x in cc));d//=p**(6*min(val(x,p) for x in dd))
    A=normvals(p,k,c%m,d%m)
    assert all(val(a,p)<k-2*val(3,p) for a in A)
    assert not possible(2,t,p,val(2,p)+2*val(3,p)+1)
    assert all(not possible(a,2*t,p,k) for a in A)
    # Explicitly enumerate the other cube/6th-power coordinate in reverse.
    for w in range(m):
        if (1-w**6)%m in A:assert not possible((1-w**3)%m,t,p,k)

def controls():
    # Both first-pair scales divisible at 2,3,7, with W/Z a unit.
    u=v=42;w=1;z=1+42**6//3;l=2
    c=505;d=(z**6-w**6)//42**6-c
    # First pair scale a unit, and a genuinely fractional independent L.
    z2=1+42**7;w2=42;u2=1;v2=42;d2=505;c2=z2**6-w2**6-d2*v2**6
    for c,d,u,v,w,z,l in ((c,d,u,v,w,z,l),(c2,d2,u2,v2,w2,z2,Fraction(1,2))):
        t=Fraction(z**3-w**3)/l**3
        assert t.denominator==1 and (c%504,d%504)==(1,1)
        assert c*u**6+d*v**6+w**6==z**6 and Fraction(l,u).denominator>1
        test=(0,0,1,1,1,(1,42),(1,42),c,d,int(t))
        for p,k in ((2,5),(3,4),(7,2)): assert not check(test,p,k)
    # At a signed seed produce a second curve point and an exact independent rational pair.
    f,e=4,1;t=f**3-e**3;P=(Fraction(12*t,f-e),Fraction(36*t*(f+e),f-e))
    Q=add(P,P)
    for n,Q in [(2,Q),(3,add(Q,P))]:
        X,Y=Q
        z=(Y+36*t)/(6*X);w=(Y-36*t)/(6*X)
        if z**6<w**6:z,w=-w,-z;n=-n
        m=z**6-w**6;k=f**6-e**6
        u,v=Fraction(1,17),Fraction(2,13)
        d=(m-k*u**6)/(u**6+v**6);c=d+k
        assert z**3-w**3==t and c>0 and d>0 and c*u**6+d*v**6==m
        scale=lcm(c.denominator,d.denominator)
        c=int(c*scale**6);d=int(d*scale**6);tt=t*scale**3
        row=(0,0,e*scale,f*scale,1,(1,1),(1,1),c,d,tt)
        for q in (7,13,19,31,37,43,61,67):
            bits=mask(q,row,27720)
            assert bits is None or (bits>>(n%27720))&1
    return 4

def run():
    rows={tuple(r[:5]):r for r in inputs()}; hist=Counter()
    for case in json.loads((ROOT/'whole-excluded.json').read_text()):
        *key,p,k=case;row=rows.pop(tuple(key));validate(row,p,k);hist[p]+=1
    for case in json.loads((ROOT/'whole-gap.json').read_text()):
        *key,p=case;row=rows.pop(tuple(key));c,d,t=row[-3:]
        assert isprime(p) and p%4==3 and val(t,p)%3 and d%p and (c-d)%p==0
        hist['ramified gap']+=1
    remaining={tuple(r) for r in json.loads((ROOT/'whole-remaining.json').read_text())}
    assert remaining==set(rows) and not json.loads((ROOT/'whole-tame.json').read_text())
    print('unrestricted rational cubic-gap scale',hist,'total excluded',sum(hist.values()),
          'uncertified in larger family',len(rows))
    print('positive free-scale and elliptic controls',controls())
if __name__=='__main__':run()
