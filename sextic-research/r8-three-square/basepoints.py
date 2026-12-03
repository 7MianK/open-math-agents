#!/usr/bin/env python3
"""Find one integral sphere point for each supplied target, preferring a cube coordinate."""
from pathlib import Path
from math import isqrt
import json
from sympy import isprime, sqrt_mod

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/'two-linear'/'five-million.json'

def two_squares(n):
    """Use only easy-to-recognize residuals; the final identity is checked exactly."""
    if n<=0:
        return None
    scalar=1
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        while n%(p*p)==0:
            n//=p*p
            scalar*=p
    double=n%2==0
    if double:
        n//=2
    if n==1:
        a,b=1,0
    elif n%4!=1 or not isprime(n):
        return None
    else:
        r0,r1=n,int(sqrt_mod(-1,n))
        while r1*r1>n:
            r0,r1=r1,r0%r1
        a,b=r1,isqrt(n-r1*r1)
        if a*a+b*b!=n:
            return None
    if double:
        a,b=a+b,abs(a-b)
    return sorted((scalar*a,scalar*b))


def point(n):
    for t in range(1,10000):
        if t**6>=n:
            break
        xy=two_squares(n-t**6)
        if xy and xy[0]>0:
            return [t**3,*xy]
    for t in range(1,10000):
        xy=two_squares(n-t*t)
        if xy and xy[0]>0:
            return [t,*xy]
    raise ValueError(n)


if __name__=='__main__':
    rows=[]
    for f,a,b,n in json.loads(SOURCE.read_text())['rows']:
        p=point(n)
        assert sum(x*x for x in p)==n
        assert f==a+b and 42**6*n==f**6-a**6-b**6
        rows.append(dict(F=f,A=a,B=b,N=n,P=p))
    assert len(rows)==437 and len({v['N'] for v in rows})==437
    (HERE/'basepoints.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
    vals=[max(v['P']) for v in rows]
    print(len(rows),'basepoints, maximum coordinate',max(vals))
