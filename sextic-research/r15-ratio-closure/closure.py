"""Independent source ratios with freely unrelated denominators."""
from collections import defaultdict,Counter
from itertools import combinations_with_replacement
from fractions import Fraction as Q
from math import gcd
from functools import cache
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

@cache
def factor(n):
    f=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            f.append((p,e))
        p=3 if p==2 else p+2
    if n>1:f.append((n,1))
    return f


def blocks(rows,nt=5,need=7):
    groups=defaultdict(list)
    for i,(a,b,mask,src) in enumerate(rows):
        if b!=1:groups[factor(b)[-1]].append(i)
    hits=[];counts=Counter()
    for (p,e),idx in sorted(groups.items()):
        mod=p**6
        val={i:pow(rows[i][0]*pow(rows[i][1]//p**e,-1,mod),6,mod) for i in idx}
        sets=[[((),0,0)]]
        for k in range(1,(nt+1)//2+1):
            group=[]
            for a in combinations_with_replacement(idx,k):
                mask=0
                for i in a:
                    m=rows[i][2]
                    if mask&m:break
                    mask|=m
                else:group.append((a,mask,sum(val[i] for i in a)%mod))
            sets.append(group)
        for k in range(2,nt+1):
            lo=k//2; hi=k-lo;lookup=defaultdict(list)
            for x,m,z in sets[lo]:lookup[z].append((x,m))
            for y,b,z in sets[hi]:
                for x,a in lookup.get((-z)%mod,()):
                    if x[-1]>y[0] or a&b or (k==nt and need is not None and a|b!=need):continue
                    hits.append((p,e,x+y,a|b));counts[k]+=1
    return groups,hits,counts


if __name__=='__main__':
    rows=json.load((ROOT/'ratios.json').open());gg,hits,cnt=blocks(rows)
    print(len(gg),len(hits),cnt)
    (ROOT/'blocks.json').write_text(json.dumps(hits,separators=(',',':'))+'\n')
    print(hits[:20])
