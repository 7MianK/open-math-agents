"""Generate exact surface points by tangent lines and secants, testing square lifts."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd, isqrt
from pathlib import Path
import argparse
import json


def normalize(v):
    g = gcd(*v)
    if not g or not v[3]:
        return None
    if v[3] < 0:
        g = -g
    return tuple(a//g for a in v)


def canonical(P):
    return (*sorted(P[:3]), P[3])


def is_point(R, P):
    return sum(x**3 for x in P[:3]) == R*P[3]**3


def tangent(P, u, v):
    # The sign and size of u,v specify fractional coordinate changes in y,z.
    x,y,z,w = P
    D = (-(y**3*u+z**3*v), x*x*y*u, x*x*z*v)
    g = gcd(*D)
    if not g:
        return None
    D = tuple(a//g for a in D)
    k = sum(a**3 for a in D)
    if not k:
        return None
    j = 3*sum(a*b*b for a,b in zip(P,D))
    return normalize([k*a-j*b for a,b in zip(P,(*D,0))])


def secant(R, P, Q):
    b = sum(x*x*y for x,y in zip(P[:3],Q[:3])) - R*P[3]**2*Q[3]
    c = sum(x*y*y for x,y in zip(P[:3],Q[:3])) - R*P[3]*Q[3]**2
    return normalize([c*x-b*y for x,y in zip(P,Q)])


def square_lift(P):
    if min(P) <= 0:
        return None
    W = P[3]
    # The primitive homogeneous square vector criterion is equivalent to
    # all ratios being squares, even when the individual coordinates are not coprime.
    roots = [isqrt(a) for a in P]
    if any(a != b*b for a,b in zip(P,roots)):
        return None
    return [Fraction(x,roots[3]) for x in roots[:3]]


def controls():
    for a,b,c,t in ((2,3,5,1),(1,1068,5,5)):
        R,rem = divmod(a**6+b**6+c**6,t**6)
        if rem:
            raise ValueError("control residual must be integral")
        S = normalize((a*a,b*b,c*c,t*t))
        T = tangent(S,2,3)
        P = tangent(T,1,-3)
        Q = secant(R,P,S)
        if P==S or Q==S or P==Q or square_lift(P) or square_lift(Q):
            raise ValueError("control must recover the lift from distinct nonsquare inputs")
        found = secant(R,P,Q)
        if found!=S or square_lift(found) != [Fraction(x,t) for x in (a,b,c)]:
            raise ValueError("failed to recover the planted sextic solution")
        if not all(is_point(R,X) for X in (S,T,P,Q,found)):
            raise ValueError("control left its surface")
        print("positive secant control:", R, [str(x) for x in square_lift(found)],flush=True)


def directions(h):
    # All directions in the declared symmetric square, up to overall sign.
    return [(m,n) for m in range(0,h+1) for n in range(-h,h+1)
            if gcd(m,n)==1 and (m>0 or n>0)]


def run(row,h):
    f,a,b,N=row
    R=f**6-a**6-b**6
    if R != 42**6*N:
        raise ValueError("seed residual mismatch")
    planted=(f*f,-a*a,-b*b,1)
    seeds={canonical(planted)}
    for u,v in directions(h):
        P=tangent(planted,u,v)
        if P:
            seeds.add(canonical(P))
    seeds=sorted(seeds)
    stats=Counter(first_points=len(seeds))
    hits=[]
    def inspect(P):
        if not is_point(R,P):
            raise ValueError("constructed point failed exact equation")
        pos = min(P[:3])>0
        if pos:
            stats['positive']+=1
            stats['square_coordinates']+=sum(isqrt(k*P[3])**2==k*P[3] for k in P[:3])
        q=square_lift(P)
        if q:
            if sum(x**6 for x in q) != R:
                raise ValueError("incorrect rational lift")
            hits.append([str(z/42) for z in q])
    for P in seeds:
        inspect(P)
    for i,P in enumerate(seeds):
        for Q in seeds[i:]:
            # Permuting P and Q together only permutes the output.
            for ys in sorted(set(permutations(Q[:3]))):
                Z=secant(R,P,(*ys,Q[3]))
                if not Z:
                    continue
                stats['affine_secants']+=1
                inspect(Z)
    return stats,hits


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--common',type=int,default=3)
    parser.add_argument('--first',type=int,default=9)
    parser.add_argument('--out',type=Path,default=Path('construction.json'))
    args=parser.parse_args()
    controls()
    rows=json.loads((Path(__file__).resolve().parents[1]/'two-linear/five-million.json').read_text())['rows']
    total=Counter();first=None;wins=[]
    for index,row in enumerate(rows):
        stats,found=run(row,args.first if index==0 else args.common)
        total.update(stats)
        if index==0:
            first=dict(stats);print('first seed',first,flush=True)
        if found:
            wins.append([row,found]);print('HIT',row,found,flush=True)
    result=dict(rows=len(rows),common_height=args.common,first_height=args.first,first=first,
                all=dict(total),wins=wins)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()
