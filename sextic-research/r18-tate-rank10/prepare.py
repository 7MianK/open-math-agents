from functools import reduce
from itertools import chain
from math import prod,gcd
import json,sys
from pathlib import Path
P=[2,3,7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241,271,277,283,307,313,331,337,349,367,373,379,397]
M=[8,9,7,25]+P[3:]
def size(h):
    n=h[-1];a=prod(M)
    while gcd(n,a)!=1:n+=1
    return n
control=[t-1 for t in [8190,10920,18480,19229,21252,24360,33354]]
def raw(fp):
    yield 0,control
    for l in open(fp):yield json.loads(l)
def main(fp,dest):
    count=0
    with open(dest,'w') as f:
        print(*M,file=f)
        for ix,h in raw(fp):
            scale=size(h) if ix else 1
            assert (ix==0 or min(h)==0) and gcd(*h)==1
            print(ix,len(h),*(u%m for m in M for u in [scale]+h),file=f);count+=1
    print('entries incl control',count,'control shift and scale',1,1)
if __name__=='__main__':main(*sys.argv[1:])
