"""Generate positive signed taxicab shapes near a degenerate rational point."""
from fractions import Fraction as Q
from math import gcd,lcm,isqrt
from functools import reduce
from collections import Counter
from pathlib import Path
from scan import HERE,obstruction,reduce6,values
from sympy import primerange,integer_nthroot
import json

def make(m,n,cj):
    T=Q(m*m,n*n); h=1-2*T;w=2+2*T+cj*T*T
    if h<=0 or w<=0:return None
    off=(1-h**6)/(3*w)
    x=(w+off)/(2*h);y=(w-off)/2
    A,F=(x-h*h)/2,(x+h*h)/2
    B,C=(y+1)/2,(y-1)/2
    if min(A,B,C)<=0:return None
    z=lcm(*(a.denominator for a in (A,B,C,F)))
    row=[int(t*z) for t in (A,B,C,F)]
    g=gcd(*row);A,B,C,F=[k//g for k in row]
    if F<=max(A,B,C):return None
    assert F**3+C**3==A**3+B**3
    R=2*((A*B)**3-(A*C)**3-(B*C)**3)
    if R<=0:return None
    assert R==F**6-A**6-B**6-C**6
    return [A,B,C,F,R]
def strong(R):
    for p,m in [(2,64),(3,729),(7,343)]+[(p,p) for p in primerange(11,332) if p%4==3]:
        if reduce6(R,p)%m not in values(m):return 'mod',p
    for p in inert:
        k=0
        while R%p==0:R//=p;k+=1
        if k%6:return 'valuation',p
    return None
inert=[q for q in primerange(3,20000) if q%4==3]
def main():
    from sys import argv
    bound=int(argv[1]) if len(argv)>1 else 250
    live=[];stats=Counter()
    for m in (6,12,18,24,30,36,42,60,84,126):
        for n in range(2*m+1,bound):
            if gcd(m,n)!=1:continue
            for cj in [-8,-4,0,4,8,12,16,24,32]:
                row=make(m,n,cj)
                if row is None:stats['outside positive']+=1;continue
                fail=strong(row[-1])
                if fail:stats[str(fail)]+=1;continue
                live.append([m,n,cj,row])
    print(bound,'total',sum(stats.values())+len(live),'live',len(live),flush=True)
    (HERE/f'pencil-{bound}.json').write_text(json.dumps(live)+'\n')
if __name__=='__main__':main()
