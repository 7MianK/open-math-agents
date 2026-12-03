"""Independent full counts of both signed rational-point boxes and algebraic checks."""
import json,math
from collections import Counter
from field_data import ROOT,cubic
from itertools import combinations
from height_bounds import bounds
from fractions import Fraction
from directions import masks
def floor_sum(n,m,a,b):
    total=0
    while True:
        q,a=divmod(a,m);total+=q*n*(n-1)//2
        q,b=divmod(b,m);total+=q*n
        v=n*a+b
        if v<m:return total
        n,b=divmod(v,m);m,a=a,m
def count(d,m,r,B):
    # b=d h; count numerators congruent r*d*h in [-B,B] directly by denominator.
    n=B//d
    a=-r*d
    return floor_sum(n,m,a,B+a)-floor_sum(n,m,a,-B-1+a)
def check():
    data=json.loads((ROOT/'fields.json').read_text());rows=data['rows'];src=rows[:3821]
    assert len({q[1] for q in src})==3821
    for m in (2,3):
        assert any(all(cubic(m,a,1)%p for a in range(p)) and m%p for p in [5,7,11,13,17,19,23,29,31,37])
    js=set(map(int,json.loads((ROOT/'joint-labels.json').read_text())))
    sums=[0,0];rd=0
    for i,(n,k,FAB) in enumerate(src):
        f=data['factors'][str(k)]
        assert math.prod(f)==k and math.isqrt(n//k)**2*k==n
        primes=[p for p in f if p>3]
        Z=math.isqrt(k*(600 if i in js else 50)**2);box=max(10**10,Z)
        for m in (2,3):
            rt={p:data['roots'][str(m)][str(p)] for p in primes};directions=masks(primes,rt)
            for d,mod,r in directions:
                assert d*mod==math.prod(primes) and math.gcd(d,mod)==1
                assert cubic(m,r,1)%mod==0
                sums[0]+=count(d,mod,r,10**10);sums[1]+=count(d,mod,r,box);rd+=1
    assert sums==[426136718,1078066194]
    accum={}
    for prefix in ['','dynamic-']:
        real=0;control=0
        for l in (ROOT/f'{prefix}points.txt').read_text().splitlines():
            i,m,a,b,u=map(int,l.split());n,k,FAB=rows[i]
            assert b*cubic(m,a,b)==k*u*u and b>0 and math.gcd(a,b)==1
            if i<3821:real+=1
            else:control+=1
        assert [real,control]==[0,5];accum[prefix or 'uniform']=control
    lifts=json.loads((ROOT/'lifts.json').read_text())
    assert any(l['index']==3822 and l['lifts']==[[15473,42459,43,1]] for l in lifts)
    return dict(genuine_twists=len(src),projective_directions=rd,independent_rectangle_counts=sums,
                controls=accum,height_bounds=bounds())
if __name__=='__main__':print(json.dumps(check(),indent=2))
