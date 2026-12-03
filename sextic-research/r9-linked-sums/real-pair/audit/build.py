"""Convert PARI's compact source to plain integer representatives modulo cubes."""
import json,sys
from math import gcd
from sympy import integer_nthroot
from pathlib import Path
S=2451910157011021615957946
RAM=(2,37,1409,1663681,14134868843801)
def compose(p,terms):
    A,B,T=1,0,1
    for a,b,t,k in terms:
        if k==-1:
            d=a*a-S*b*b
            a,b,t=a*t,-b*t,d
        A,B,T=A*a+B*b*S,A*b+B*a,T*t
        c=gcd(gcd(A,B),T)
        A//=c;B//=c;T//=c
    A*=T*T;B*=T*T
    g=gcd(A,B)
    for q in set(RAM+(p,))-{1}:
        e=0
        while g%q==0:g//=q;e+=1
        k=q**(3*(e//3))
        A//=k;B//=k
    assert integer_nthroot(g,3)[1]
    return [p,A//g,B//g]
if __name__=='__main__':
    for row in map(json.loads,sys.stdin):
        print(json.dumps(compose(*row),separators=(',',':')))
