"""All integers in nine explicitly specified high short intervals."""
from math import gcd
import time
from search import Engine
def run(width):
    start=time.monotonic();E=Engine(10**60);seen=0;coprime=0;hits=[];reduced_targets={}
    for d in [25,30,35,40,45,50,55,59,60]:
        lo=10**d if d<60 else 10**60-width
        hi=lo+width
        for F in range(lo,hi+1):
            seen+=1
            if gcd(F,42)==1:coprime+=1
            f=F
            for p in (2,3,7):
                while f%p==0:f//=p
            if f not in reduced_targets:reduced_targets[f]=E.solve(f**6)
            for row in reduced_targets[f]:
                row=tuple((F//f)*x for x in row)
                assert sum(x**6 for x in row)==F**6
                hits.append((F,row));print("FOUND",F,row,flush=True)
        print(d,"completed",flush=True)
    print("integer RHS",seen,"primitive-eligible",coprime,"distinct primitive targets",len(reduced_targets),"stage counts",dict(E.stats),"positive witnesses",hits,"seconds",round(time.monotonic()-start,2))
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
