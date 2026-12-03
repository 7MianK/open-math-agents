"""Check wild Kummer characters from x minus the p-adic 2-torsion root."""
from pathlib import Path
from math import gcd
from fractions import Fraction
import json,runpy,sys
ROOT=Path(__file__).resolve().parent
cover=runpy.run_path(str(ROOT/'cover-sieve.py'))
from parity import inputs, val, cube_ratio
from search import add

def valuation(x,p):
    return val(x.numerator,p)-val(x.denominator,p)

def cls(x,p):
    a=x.numerator;b=x.denominator;i=val(a,p);j=val(b,p)
    m=8 if p==2 else 3
    unit=(a//p**i)*pow(b//p**j,-1,m)%m
    if p==2:
        assert (i-j)%2==0
        return unit
    assert unit==1
    return 3 if (i-j)%2 else 1

def direct(x,t,p):
    a=432*t*t
    if x**3==a:return 3
    n=val(a,p)
    assert n%3==0
    u=a//p**n;m=1;roots=[0]
    for step in range(1,100):
        old=m;m*=p
        roots=[r+i*old for r in roots for i in range(p) if ((r+i*old)**3-u)%m==0]
        assert roots
        diffs=[x-r*p**(n//3) for r in roots]
        if all(y and valuation(y,p)+2*val(2,p)+1<=step+n//3 for y in diffs):
            classes={cls(y,p) for y in diffs}
            if len(classes)==1:return classes.pop()
    raise RuntimeError('insufficient local precision')

def controls():
    seen=set();count=0
    for row in inputs():
        _,_,e,f,sg,*_=row;t=row[-1]
        for p in (2,3):
            if not cube_ratio(2,t,p):continue
            ar=val(f+sg*e,p)-val(f-sg*e,p)
            delta=cover['char_from_eta'](ar,p)
            if (p,delta) in seen:continue
            seen.add((p,delta))
            P=(Fraction(12*t,f-sg*e),Fraction(36*t*(f+sg*e),f-sg*e));R=None
            for j in range(1,11):
                R=add(R,P)
                if R is None:continue
                assert direct(R[0],t,p)==(delta if j%2 else 1)
                count+=1
        if len(seen)==6:break
    assert seen=={(2,1),(2,3),(2,5),(2,7),(3,1),(3,3)}
    return count

def local(cv,p,n):
    for h in range(1,81):
        for a,b in [(i,h) for i in range(-h,h+1)]+[(h,i) for i in range(1,h)]+[(-h,i) for i in range(1,h)]:
            if gcd(a,b)!=1:continue
            R=cover['evaluate'](cv[0],a,b,4)
            if not cover['square_padic'](R,p):continue
            x=cover['evaluate'](cv[1],a,b,4)/R
            return direct(x,n,p)
    return None

if __name__=='__main__':
    print('rational elliptic multiple character checks',controls())
    c=0
    for T,n,cvs in map(json.loads,(ROOT/'parity-covers.jsonl').read_text().splitlines()):
        if not n:continue
        for p in (2,3):
            if not cube_ratio(2,T,p):continue
            for cv in cvs:
                expected=cover['wild_example'](cv,p,n)
                actual=local(cv,p,n)
                assert actual==expected
                c+=int(actual is not None)
    print('explicit p-adic root comparisons on Selmer basis quartics',c)
