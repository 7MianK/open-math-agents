"""Exact S-smooth sum-of-five search at specified (unbounded-exponent) targets."""
from bisect import bisect_left,bisect_right
from collections import defaultdict,Counter
from itertools import combinations_with_replacement
from math import gcd
import argparse,json,time
from sympy import primerange

PS=(7,3,2)
MOD=42**6
def smooth(bound):
    seq=[1]
    for p in (2,3,7):
        old=seq;seq=[]
        for x in old:
            while x<=bound:
                seq.append(x);x*=p
    return sorted(seq)

class Engine:
    def __init__(self,bound):
        self.bound=bound;self.x=smooth(bound);self.s=[x**6 for x in self.x]
        self.values=dict(zip(self.s,self.x));self.stats=Counter()
        self.unit=[defaultdict(list) for p in PS]
        supports=[[] for _ in range(8)]
        for x,s in zip(self.x,self.s):
            mask=sum(1<<j for j,p in enumerate(PS) if x%p)
            item=(s,x,mask,s%19,s%13)
            for j,p in enumerate(PS):
                if mask>>j&1:self.unit[j][s%p**6].append(item)
            supports[7^mask].append(s)
        self.pairs=set()
        for i in range(8):
            for j in range(i,8):
                if i&j:continue
                yy=supports[j]
                for u in supports[i]:
                    self.pairs.update(u+v for v in yy)
        self.singleton=[y for i in (0,1,2,4) for y in supports[i]]
        self.modfilters=[]
        for m in (64,729,49,13,19,37,61,163):
            rr={x%m for x in self.s}
            good=[False]*m
            for u in rr:
                for v in rr:good[(u+v)%m]=True
            if not all(good):self.modfilters.append((m,good))
        print("smooth bases",len(self.s),"normalized pair sums",len(self.pairs),flush=True)

    def pair(self,T):
        for m,tab in self.modfilters:
            if not tab[T%m]:return []
        # For two summands, at each 2,3,7 the valuation of the smaller
        # base is exactly floor(v_p(T)/6), since the reduced unit count is 1 or 2.
        g=1
        for p in PS:
            p6=p**6
            while T%p6==0:
                T//=p6;g*=p
        if T not in self.pairs:return []
        out=[]
        for s in self.singleton:
            other=self.values.get(T-s)
            if other is not None and gcd(self.values[s],other)==1:
                out.append((g*self.values[s],g*other))
        assert out
        return out

    def tail(self,T,k):
        if T<k:return []
        if k==2:return self.pair(T)
        out=[]
        lo=bisect_left(self.s,(T+k-1)//k)
        hi=bisect_right(self.s,T-(k-1))
        for j in range(lo,hi):
            for row in self.tail(T-self.s[j],k-1):
                out.append((self.x[j],*row))
        return out

    def solve(self,N,force=True):
        out=set()
        # Unit sixth powers modulo 19 are 1,7,11. The 4+1 pattern is unique.
        rep={11:1,7:11,1:7}.get(N%19)
        if rep is None or N%13 not in (1,12):return out
        exc=rep*7%19
        pos=3 if N%13==1 else 2
        if force:self.stats['passed 13,19']+=1
        pools=[]
        for j,p in enumerate(PS):
            items=self.unit[j][N%p**6]
            accepted=[]
            for row in items:
                if row[0]>=N:break
                if row[3] not in (rep,exc):continue
                if any(row[2]>>h&1 and row[0]%q**6!=N%q**6 for h,q in enumerate(PS)):
                    continue
                accepted.append(row)
            if not accepted:return out
            pools.append(accepted)
        if force:self.stats['all marker pools nonempty']+=1
        def rec(j,used,terms,rem,nexc,npos):
            if j==3:
                k=5-len(terms)
                if rem<k*MOD or not (0<=pos-npos<=k):return
                assert rem%MOD==0
                if force:self.stats['tails '+str(k)]+=1
                for row in self.tail(rem//MOD,k):
                    sol=tuple(sorted(terms+tuple(42*x for x in row)))
                    assert len(sol)==5 and sum(x**6 for x in sol)==N
                    out.add(sol)
                return
            if used>>j&1:
                rec(j+1,used,terms,rem,nexc,npos)
                return
            for s,x,mask,e19,e13 in pools[j]:
                if s>=rem:break
                if mask&used or nexc+(e19==exc)>1 or npos+(e13==1)>pos:continue
                rec(j+1,used|mask,terms+(x,),rem-s,nexc+(e19==exc),npos+(e13==1))
        rec(0,0,(),N,0,0)
        return out

def targets(low,high,prime_bound):
    out=[]
    for p in primerange(5,prime_bound+1):
        if p==7:continue
        x=1;e=0
        while x<=high//p:
            x*=p;e+=1
            if x>=low:out.append((x,p,e))
    return sorted(out)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--digits',type=int,default=60)
    ap.add_argument('--low',type=int,default=25)
    ap.add_argument('--prime',type=int,default=500)
    args=ap.parse_args();start=time.monotonic()
    E=Engine(10**args.digits)
    for xs in [(216,56,189,84,168),(49,216,84,84,168),(1,84,84,84,168)]:
        out=E.solve(sum(x**6 for x in xs),False)
        assert tuple(sorted(xs)) in out
    print("Recovered all three planted targets with two, three, and four remaining terms.",flush=True)
    lst=targets(10**args.low,10**args.digits,args.prime)
    found=[]
    for F,p,e in lst:
        for row in E.solve(F**6):
            found.append([F,row]);print("FOUND",F,row,flush=True)
    print("target count",len(lst),"first and last",lst[0],lst[-1])
    print("counts",dict(E.stats),"positive witnesses",found,"seconds",round(time.monotonic()-start,2))
if __name__=='__main__':main()
