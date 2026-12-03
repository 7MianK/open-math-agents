from pathlib import Path
from functools import lru_cache
from math import gcd
from collections import Counter
import json
HERE=Path(__file__).resolve().parent
@lru_cache(None)
def values(m):
    v={pow(i,6,m) for i in range(m)}
    return {(a+b)%m for a in v for b in v}
def reduce6(r,p):
    while r%p**6==0:r//=p**6
    return r
def obstruction(r):
    for p,m in ((2,64),(3,729),(7,343),(19,19),(31,31),(43,43)):
        if reduce6(r,p)%m not in values(m):return p
    return None
def orient(p):
    a,b,c,f=sorted(p)
    # The outer pair is the only possible pair containing the largest entry; sorted middle pair sums to it.
    assert a**3+f**3==b**3+c**3
    r=f**6-a**6-b**6-c**6
    assert r==2*((b*c)**3-(a*b)**3-(a*c)**3)
    return [a,b,c,f,r]
def main():
    count=Counter();s=[]
    for l in (HERE.parent/'r9-taxicab'/'shapes.txt').read_text().splitlines():
        row=orient(list(map(int,l.split()))[:4]);r=row[-1]
        if r<=0:count['nonpositive']+=1;continue
        p=obstruction(r)
        if p:count[p]+=1
        else:s.append(row)
    print(count,'remaining',len(s))
    (HERE/'short.json').write_text(json.dumps(s)+'\n')
if __name__=='__main__':main()
