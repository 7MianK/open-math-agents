"""Enumerate reduced positive rational pairs whose sixth powers have integral sum."""
import argparse
from collections import Counter
from functools import cache
from math import gcd,isqrt
from pathlib import Path
import json
from sympy.ntheory.residue_ntheory import primitive_root

HERE=Path(__file__).resolve().parent

def smallest_factors(b):
    table=list(range(b+1))
    for p in range(2,isqrt(b)+1):
        if table[p]==p:
            for m in range(p*p,b+1,p):
                if table[m]==m:table[m]=p
    return table

@cache
def roots(p,e):
    # In F_p^* solve 6k=(p-1)/2 relative to a primitive generator.
    g=int(primitive_root(p,smallest=False))
    order=p-1
    q=gcd(6,order)
    assert order//2%q==0
    k=((order//2//q)*pow(6//q,-1,order//q))%(order//q)
    rs={pow(g,k+j*(order//q),p) for j in range(q)}
    target=p**(6*e)
    m=p
    while m<target:
        m=min(m*m,target)
        rs={(x-(pow(x,6,m)+1)*pow(6*x**5,-1,m))%m for x in rs}
    assert len(rs)==q and all(pow(x,6,target)==target-1 for x in rs)
    return target,sorted(rs)

def lattice(m,r,bound):
    a,b=m,0
    c,d=r,1
    while True:
        aa=a*a+b*b;cc=c*c+d*d
        if cc<aa:a,b,c,d,aa=c,d,a,b,cc
        z=a*c+b*d
        if 2*abs(z)<=aa:break
        k=(2*z+aa)//(2*aa);c,d=c-k*a,d-k*b
    if a*d-b*c<0:c,d=-c,-d
    assert a*d-b*c==m
    corners=(0,a*bound,(a-b)*bound)
    for j in range(-(-min(corners)//m),max(corners)//m+1):
        # The triangle is 1 <= u < v <= bound (a diagonal point has d=1).
        lo,hi=None,None
        for k,x in ((a,1-c*j),(b-a,1-(d-c)*j),(-b,d*j-bound)):
            if k>0:
                t=-(-x//k);lo=t if lo is None else max(t,lo)
            elif k<0:
                t=x//k;hi=t if hi is None else min(t,hi)
            elif x>0:lo,hi=1,0;break
        assert lo is not None and hi is not None
        for k in range(lo,hi+1):
            u,v=k*a+j*c,k*b+j*d
            assert 0<u<v<=bound
            yield u,v

def make(H,D):
    spf=smallest_factors(D)
    counts=Counter();cases=branches=0;result=[]
    for den in range(2,D+1):
        d=den;factors=[]
        while d>1:
            p=spf[d]
            if p%4!=1:break
            e=0
            while d%p==0:d//=p;e+=1
            factors.append((p,e))
        if d!=1:continue
        m=1;rs=[0]
        for p,e in factors:
            k,ss=roots(p,e)
            inv=pow(m,-1,k)
            rs=[r+m*((s-r)*inv%k) for s in ss for r in rs]
            m*=k
        assert m==den**6
        cases+=1;branches+=len(rs)
        for r in rs:
            for u,v in lattice(m,r,H*den):
                if gcd(v,den)!=1:continue
                n,v0=divmod(u**6+v**6,m)
                assert v0==0 and gcd(u,den)==1
                result.append((n,u,v,den));counts[den]+=1
    return sorted(result),dict(height=H,denominator_bound=D,eligible=cases,lattices=branches,
                               records=len(result),integers=len({r[0] for r in result}),
                               nonempty=sorted(counts.items()),min_row=min(result,default=None),max_row=max(result,default=None))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('H',type=int);p.add_argument('D',type=int);a=p.parse_args()
    seq,stats=make(a.H,a.D);stem=f'pairs-{a.H}-{a.D}'
    (HERE/f'{stem}.tsv').write_text(''.join('\t'.join(map(str,row))+'\n' for row in seq))
    (HERE/f'{stem}.json').write_text(json.dumps(stats,separators=(',',':'))+'\n')
    print(stats)
