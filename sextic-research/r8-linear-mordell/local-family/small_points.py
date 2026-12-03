"""Independent rational arithmetic for the eight input multiples and finite prime list."""
from fractions import Fraction
from math import isqrt
import json
from pathlib import Path


def add(P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and y==-v:return None
    m=(3*x*x+96*x+279)/(2*y) if x==u else (v-y)/(u-x)
    w=m*m-48-x-u
    return w,m*(x-w)-y


def multiply(P,n):
    R=None
    while n:
        if n%2:R=add(R,P)
        P=add(P,P);n//=2
    return R


def rational_valuation(q,p):
    n,d=q.numerator,q.denominator;e=0
    while n%p==0:n//=p;e+=1
    while d%p==0:d//=p;e-=1
    return e,n,d


def main():
    data=json.loads(Path(__file__).with_name('certificate.json').read_text())
    for h in data['table']:
        p,m,e,k=h['p'],h['m'],h['a'],h['k']
        x,y=multiply((Fraction(3),Fraction(36)),m)
        if y*y!=x*(x*x+48*x+279):raise ValueError('off the curve')
        vz,n,d=rational_valuation(-x/y,p)
        if vz!=e or n*pow(d,-1,p**k)%p**k!=h['zunit'] or rational_valuation(x,p)[0]!=-2*e:
            raise ValueError('incorrect local anchor')
    anis=[]
    for p in range(5,401):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
        powers={pow(j,6,p) for j in range(p)}
        if not any((-1-t)%p in powers for t in powers):anis.append(p)
    if anis!=[7,31,67,79,139,223]:raise ValueError('unexpected anisotropic primes')
    print('Eight exact small-multiple valuations and unit residues verified.')
    print('Fermat sextic anisotropic for p>3 only at',anis)


if __name__=='__main__':
    main()
