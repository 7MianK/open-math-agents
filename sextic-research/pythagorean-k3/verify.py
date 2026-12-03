#!/usr/bin/env python3
"""Cross-check the K3 point list and scan Euclid's primitive Pythagorean triples."""
import argparse
import json
import math
from itertools import combinations_with_replacement
from pathlib import Path

from sympy import factorint, integer_nthroot


def small_census(bound):
    """Brute force with no local prime sieve; independent of the C++ enumeration."""
    rows = []
    for a, b, c in combinations_with_replacement(range(1,bound+1),3):
        if math.gcd(a,b,c)>1:
            continue
        q,r=divmod(a**6+b**6+c**6,3)
        h=math.isqrt(q)
        if not r and h*h==q:
            rows.append([a,b,c,h])
    return rows


def class_data(h):
    kernel=math.prod(int(p)**(v%3) for p,v in factorint(h).items())
    scale, exact=integer_nthroot(h//kernel,3)
    assert exact
    return kernel,int(scale)


def scan(rows, bound):
    by_kernel={}
    for a,b,c,h in rows:
        kernel,scale=class_data(h)
        by_kernel.setdefault(kernel,[]).append((a,b,c,scale))
    triangles=0
    matches=[]
    for m in range(2,bound+1):
        for n in range(1+(m%2),m,2):
            if math.gcd(m,n)!=1:
                continue
            triangles+=1
            leg=m*m-n*n
            other=2*m*n
            hyp=m*m+n*n
            product=leg*other*hyp
            for kernel,fibres in by_kernel.items():
                if product%kernel:
                    continue
                root, exact=integer_nthroot(product//kernel,3)
                if not exact:
                    continue
                for a,b,c,scale in fibres:
                    g=math.gcd(root,scale)
                    numerator,denominator=root//g,scale//g
                    terms=[denominator*leg,denominator*other,numerator*a,numerator*b,numerator*c]
                    target=denominator*hyp
                    matches.append(dict(m=m,n=n,terms=terms,target=target,
                                        balance=sum(x**6 for x in terms)-target**6))
    return triangles,matches


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('points',type=Path)
    parser.add_argument('--euclid-bound',type=int,default=2000)
    args=parser.parse_args()
    rows=json.loads(args.points.read_text())
    assert rows==sorted(rows) and len(set(map(tuple,rows)))==len(rows)
    for a,b,c,h in rows:
        assert 0<a<=b<=c and h>0 and math.gcd(a,b,c)==1 and a**6+b**6+c**6==3*h*h
    assert small_census(101)==[r for r in rows if r[2]<=101]
    # The test triangle (3,4,5) has product 60. Choose cube-equivalent H with
    # denominator 3 in the scaling ratio, to exercise the non-integral path.
    _,unit_controls=scan([(1,1,1,60)],2)
    assert len(unit_controls)==1 and unit_controls[0]['terms']==[3,4,1,1,1] and unit_controls[0]['target']==5
    _,controls=scan([(1,1,1,60*27)],2)
    assert len(controls)==1 and controls[0]['terms']==[9,12,1,1,1] and controls[0]['target']==15
    triangles,matches=scan(rows,args.euclid_bound)
    assert all(result['balance']==0 for result in matches)
    print(json.dumps(dict(primitive_k3_points=len(rows), independent_brute_bound=101,
                          primitive_pythagorean_triangles=triangles,
                          euclid_bound=args.euclid_bound, matches=matches),indent=2))


if __name__=='__main__':
    main()
