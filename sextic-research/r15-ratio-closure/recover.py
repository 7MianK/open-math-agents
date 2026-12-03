from collections import defaultdict,Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
from math import gcd
from functools import cache
import json,sys
from closure import factor,ROOT
MOD=(1<<61)-1

def root6(n):
    if n<=0:return None
    hi=1<<((n.bit_length()+5)//6);lo=1
    while lo<hi:
        mid=(lo+hi)//2
        if mid**6<n:lo=mid+1
        else:hi=mid
    return lo if lo**6==n else None


def recover(rows,hits,target=Q(1),nt=5,need=7):
    rats=[Q(a,b) for a,b,_,_ in rows];keys=[factor(b)[-1] if b>1 else (0,0) for a,b,_,_ in rows]
    nums=[pow(a*pow(b,-1,MOD),6,MOD) for a,b,_,_ in rows]
    rv=set(rats)
    r6=lambda i:rats[i]**6
    stat=Counter();free=[];answers=set()
    for p,e,idx,m in hits:
        rem=target-sum((r6(i) for i in idx),Q(0))
        cnt=nt-len(idx);stat['top'+str(len(idx))]+=1
        if rem<0 or (rem==0 and cnt):continue
        stat['positive_or_exact']+=1
        residue=rem.numerator*pow(rem.denominator,-1,MOD)%MOD
        def verify(ids):
            if sum(r6(i) for i in ids)!=rem:return
            ans=tuple(sorted(rats[i] for i in list(idx)+list(ids)))
            assert len(ans)==nt and sum(x**6 for x in ans)==target
            answers.add(ans)
        if cnt==0:
            if rem==0 and m==need:verify([])
            continue
        if cnt==1:
            a,b=root6(rem.numerator),root6(rem.denominator)
            if a is not None and b is not None:
                r=Q(a,b);free.append((idx,r))
                if r in rv:
                    j=rats.index(r)
                    if keys[j]<(p,e) and rows[j][2]|m==need and not (rows[j][2]&m):verify([j])
            continue
        assert cnt in (2,3)
        # Partition remaining masks and exploit a 61-bit index; every match is checked over Q.
        by=[[] for _ in range(8)]
        for i,(_,_,s,_) in enumerate(rows):
            if keys[i]<(p,e) and not (s&m):by[s].append(i)
        dic=[defaultdict(list) for _ in range(8)]
        for s in range(8):
            for i in by[s]:dic[s][nums[i]].append(i)
        for masks in combinations_with_replacement(range(8),cnt):
            v=m
            for s in masks:
                if v&s:break
                v|=s
            else:
                if v!=need:continue
                ss=sorted(masks,key=lambda k:len(by[k]))
                if cnt==2:
                    a,b=ss
                    for i in by[a]:
                        for j in dic[b].get((residue-nums[i])%MOD,()):verify([i,j])
                else:
                    a,b,c=ss
                    for i in by[a]:
                        for j in by[b]:
                            if a==b and j<i:continue
                            for k in dic[c].get((residue-nums[i]-nums[j])%MOD,()):verify([i,j,k])
    return stat,answers,free

if __name__=='__main__':
    name=sys.argv[1];rows=json.load((ROOT/f'{name}.json').open());hits=json.load((ROOT/f'{name}-top.json').open())
    s,a,f=recover(rows,hits)
    print(dict(s),'witnesses',[[str(r) for r in o] for o in a],'free final',[(idx,str(r)) for idx,r in f])
