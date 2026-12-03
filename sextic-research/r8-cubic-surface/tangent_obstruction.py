"""Check all-denominator nonexistence certificates for signed-square tangent planes."""
from collections import Counter
from math import isqrt
from pathlib import Path
import json

QUAD_SCALE = 42**4
PRIMES = (19, 43, 47, 79, 103, 127, 179, 283, 331, 419)
RAMIFIED = {
    2469023: 436899194111, 2801003: 167, 3631963: 167,
    4243235: 11, 4610651: 59, 4733123: 2298168347,
}


def require(h, message):
    if not h:
        raise ValueError(message)


def prime(p):
    return p >= 2 and all(p%i for i in range(2,isqrt(p)+1))


def vp(n, p):
    e = 0
    while n%p == 0:
        n //= p
        e += 1
    return e


def finite_point(p, coeffs, n, m):
    """Square-coordinate solution of both forms in projective three-space over Fp."""
    values = [(z,pow(z,3,p)) for z in {i*i%p for i in range(p)}]
    def exists(left, middle, right, n, m):
        lookup={(z3,coeffs[0]*z%p) for z,z3 in left}
        return any(((n-u3-v3)%p,(m-coeffs[1]*u-coeffs[2]*v)%p) in lookup
                   for u,u3 in middle for v,v3 in right)
    if exists(values,values,values,n,m):
        return True
    # W=0: normalize the first nonzero base to 1.
    for j in range(3):
        sets=[[(0,0)]]*j + [[(1,1)]] + [values]*(2-j)
        if exists(*sets,0,0):
            return True
    return False


def ramified(f,a,b,n,p):
    require(prime(p) and p > 7 and n%p == 0 and vp(n,p)%6 != 0, 'ramified prime condition')
    P=tuple(x%p for x in (f*f,-a*a,-b*b))
    require(any(P) and sum(x**3 for x in P)%p == 0, 'Fermat point')
    coeff=tuple(x*x%p for x in P)
    directions=[(coeff[1],-coeff[0],0), (coeff[2],0,-coeff[0]), (0,coeff[2],-coeff[1])]
    D=next(d for d in directions if any((P[i]*d[j]-P[j]*d[i])%p
                                        for i,j in ((0,1),(0,2),(1,2))))
    require(sum(x*y for x,y in zip(coeff,D))%p == 0, 'tangent direction')
    u=sum(x*y*y for x,y in zip(P,D))%p
    v=sum(y**3 for y in D)%p
    require(u or v, 'tangent line contained in cubic')
    Q=tuple((v*x-3*u*y)%p for x,y in zip(P,D))
    require(any(Q) and sum(x**3 for x in Q)%p == 0 and
            sum(x*y for x,y in zip(coeff,Q))%p == 0,'third intersection')
    def projectively_square(point):
        chars={pow(x,(p-1)//2,p) for x in point if x%p}
        return len(chars) == 1
    return not projectively_square(P) and not projectively_square(Q)


def local_controls():
    # A planted affine square point with a generically nonintegral chart.
    for p in (3,5,7,13,19):
        us=[1,4,9]
        coeff=[6,12,17]
        n=sum(x**3 for x in us)
        m=sum(x*y for x,y in zip(us,coeff))
        require(finite_point(p,coeff,n,m),'positive affine control')
        # The projective pole (1:i:0:0) works at 5, with i²=-1.
        if p==5:
            require(finite_point(p,[1,1,1],3,2),'positive pole control')


def main():
    local_controls()
    rows=json.loads((Path(__file__).resolve().parents[1]/'two-linear/five-million.json').read_text())['rows']
    counts=Counter(); live=[]; certificates=[]
    for f,a,b,n in rows:
        require(f==a+b and f**6-a**6-b**6 == 42**6*n and n>0,'seed residual')
        cause=None
        for p,mod in ((2,8),(3,9),(7,7)):
            require(f%p != 0 and ((a%p==0) != (b%p==0)),'marked-prime unit signatures')
            n0=n//(p**(6*(vp(n,p)//6)))
            if n0%mod!=1:
                cause=('marked',p)
                break
        if not cause:
            for p in PRIMES:
                require(prime(p), 'bad prime')
                if not finite_point(p,[pow(x,4,p) for x in (f,a,b)],n,QUAD_SCALE*n):
                    cause=('projective',p)
                    break
        if not cause and f in RAMIFIED:
            p=RAMIFIED[f]
            require(ramified(f,a,b,n,p),'ramified tangent branches not both excluded')
            cause=('ramified',p)
        if cause:
            counts[cause[0]]+=1
            certificates.append([f,*cause])
        else:
            live.append(f)
    require(len(rows)==437 and live==[615313], 'coverage')
    print(json.dumps(dict(seeds=len(rows),excluded=dict(counts),unresolved=live,
                          certificates=certificates),indent=2))


if __name__=='__main__':
    main()
