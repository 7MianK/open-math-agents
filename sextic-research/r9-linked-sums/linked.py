"""Independent two-scale completions of a balanced three-against-three identity."""
from itertools import product
from math import gcd,isqrt
from collections import Counter
from functools import cache
from pathlib import Path
import re,csv,json
ROOT=Path(__file__).resolve().parent

def identities():
    data=set()
    for item in csv.DictReader((ROOT/'source.csv').open(encoding='utf-8')):
        sides=[]
        for side in item['Identity'].split(' = '):
            if not re.fullmatch(r'[0-9]+\^6(?: \+ [0-9]+\^6){2}',side):raise ValueError(side)
            sides.append(tuple(sorted(int(i) for i in re.findall(r'(\d+)\^6',side))))
        assert len(sides)==2 and min(*sides[0],*sides[1])>0 and not set(sides[0])&set(sides[1])
        scale=gcd(*sides[0],*sides[1]);a,b=sorted(tuple(x//scale for x in side) for side in sides)
        assert sum(x**6 for x in a)==sum(x**6 for x in b)
        data.add((a,b))
    return sorted(data)

@cache
def powers(p):
    m=8 if p==2 else 9 if p==3 else p
    return m,tuple({pow(i,6,m) for i in range(m)})

def locate(coefficients,p):
    """Look for a primitive point at the least term valuation. Each leading
    coordinate may be normalized to 1, including in mixed valuation classes."""
    m,vals=powers(p);v=[];u=[]
    for a in coefficients:
        exp=0
        while a%p==0:a//=p;exp+=1
        v.append(exp%6);u.append(a%m)
    for j in range(3):
        i,k=(j+1)%3,(j+2)%3
        l=u[i]*pow(p,(v[i]-v[j])%6,m)%m;r=u[k]*pow(p,(v[k]-v[j])%6,m)%m
        allowed={(-u[j]-l*x)%m for x in vals}
        if any(r*y%m in allowed for y in vals):return True
    return False

def primes(hi):return [k for k in range(2,hi+1) if all(k%p for p in range(2,isqrt(k)+1))]

def run():
    seeds=identities();rows=set()
    for a,b in seeds:
        s=sum(x**6 for x in a)
        for side,other in ((a,b),(b,a)):
            for f in side:rows.add((s,s-f**6,f,side,other))
    survivors=[];reject=Counter()
    for s,d,f,side,other in sorted(rows):
        bad=next((p for p in primes(400) if not locate([s,d,-1],p)),None)
        if bad:reject[bad]+=1
        else:survivors.append([s,d,f,side,other])
    print('identities',len(seeds),'choices',len(rows),'excluded',sorted(reject.items()),'survivors',len(survivors))
    (ROOT/'survivors.json').write_text(json.dumps(survivors)+'\n')
if __name__=='__main__':run()
