"""Recover every rational intersection on each surviving rational line."""
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
from sympy import Poly, symbols
import argparse
root=Path(__file__).resolve().parent;w=symbols('w')
def scan(coefpath,ptr):
    coeff=list(map(int,(root/coefpath).read_text().split()))
    def f(v):
        x,y,z=v
        return sum(e*x**i*y**j*z**(3-i-j)for e,(i,j) in zip(coeff,((i,j)for i in range(4)for j in range(4-i))))
    result=set();n=0
    for line in (root/ptr).read_text().splitlines():
        n+=1;l=list(map(int,line.split()));i=next(j for j in range(3)if l[j])
        a,b=[j for j in range(3)if j!=i]
        def coords(u,v):
            out=[0,0,0];out[i]=-l[a]*u-l[b]*v;out[a]=l[i]*u;out[b]=l[i]*v
            return out
        h=Poly(f(coords(w,1)),w)
        assert not h.is_zero
        uv=[(int(t.p),int(t.q))for t in h.ground_roots()] + ([(1,0)] if h.degree()<3 else [])
        for u,v in uv:
            point=coords(u,v);g=gcd(*point);point=[j//g for j in point]
            if next(j for j in point if j)<0:point=[-j for j in point]
            assert f(point)==0
            result.add(tuple(point))
    print('rational lines',n,'intersection points',sorted(result))
if __name__=='__main__':
    q=argparse.ArgumentParser();q.add_argument('coef');q.add_argument('lines');z=q.parse_args();scan(z.coef,z.lines)
