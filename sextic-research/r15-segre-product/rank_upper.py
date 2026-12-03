"""Elementary rational-2-isogeny rank upper bound for each live Mordell twist."""
import json,sys
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path
from sympy import sqrt_mod


@cache
def roots(p,a,c):
    s=sqrt_mod(a*a-4*c,p,all_roots=True)
    return tuple((-a+int(t))*pow(2,-1,p)%p for t in s)


def square(t,p):return pow(t%p,(p-1)//2,p)==1


def near_odd(D,d,p,a,c):
    if d%p:
        return square(d,p) or square(c*d,p)
    unit=D//p*pow((d//p)%p,-1,p)%p
    return any(square(unit*r,p) for r in roots(p,a,c))


@cache
def mod_data(p,h):
    m=p**h
    return {n*n%m for n in range(m)},[(n*n%m,1) for n in range(m)]+[(1,n*n%m) for n in range(0,m,p)]


def small(D,d,p,h,a,c):
    m=p**h;squares,chart=mod_data(p,h)
    q=d%m;r=a*D%m;s=(c*D*D//d)%m
    return any((q*x*x+r*x*y+s*y*y)%m in squares for x,y in chart)


def upper(D,ps):
    assert D==prod(ps) and all(p>3 for p in ps)
    base=[3]+ps;ds=[prod(S) for i in range(len(base)+1) for S in combinations(base,i)]
    vals=[]
    for a,c,sgns in [(-3,3,[1]),(6,-3,[1,-1])]:
        live=[]
        for k in ds:
            for sign in sgns:
                d=sign*k
                if all(near_odd(D,d,p,a,c) for p in ps) and small(D,d,2,10,a,c) and small(D,d,3,6,a,c):live.append(d)
        vals.append(live)
    upper= (len(vals[0])*len(vals[1])//4).bit_length()-1
    return upper,vals


if __name__=='__main__':
    for path in sys.argv[1:]:
        for line in Path(path).read_text().splitlines():
            d=json.loads(line);D=d['squarefree'];ps=[p for p,e in d['factors'] if e%2];r,aa=upper(D,ps)
            print(json.dumps(dict(u=d['u'],v=d['v'],D=D,rank_upper=r,class_counts=[len(a) for a in aa],classes=aa)),flush=True)
