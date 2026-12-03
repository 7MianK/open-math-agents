"""Independent direct enumeration through a small bound with many planted RHS values."""
from collections import defaultdict
from itertools import combinations_with_replacement
from math import gcd
from search import Engine

def is_smooth(x):
    for p in (2,3,7):
        while x%p==0:x//=p
    return x==1

def main():
    h=160
    e=Engine(h)
    bases=[x for x in range(1,h+1) if is_smooth(x)]
    assert bases==e.x
    data=[(x,x**6,int(x%2!=0)+8*int(x%3!=0)+64*int(x%7!=0)) for x in bases]
    sums=defaultdict(set)
    for z in combinations_with_replacement(data,5):
        if sum(t[2] for t in z)!=73:continue
        n=sum(t[1] for t in z)
        if n<=h**6 and n%13 in (1,12) and n%19 in (1,7,11):
            sums[n].add(tuple(t[0] for t in z))
    assert len(sums)>10
    for n,v in sums.items():assert e.solve(n,False)==v
    for f in range(1,h+1):
        if gcd(f,42)==1:assert e.solve(f**6,False)==sums.get(f**6,set())
    print("complete arbitrary-integer oracle targets",len(sums),"tuples",sum(map(len,sums.values())),"height",h)
if __name__=='__main__':main()
