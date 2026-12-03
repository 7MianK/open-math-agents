"""Exact necessary local tests on globally assigned sixth-power-free factors."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd
import json
from pathlib import Path

def factor(n):
    out={}
    p=2
    while p*p<=n:
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
        p=3 if p==2 else p+2
    if n>1:out[n]=1
    return out

def forms(f,e):
    return (f-e,f+e,f*f+f*e+e*e,f*f-f*e+e*e)

def allocations(k):
    valuations=factor(k)
    bases=[(1,1,1,1)]
    for p in sorted({2,3}|set(valuations)):
        v=valuations.get(p,0)%6
        if p==2:
            choices=[((v-1)%6,1,0,0),(1,(v-1)%6,0,0)]
        elif p==3:
            choices=[((v-1)%6,0,1,0),(0,(v-1)%6,0,1)]
        else:
            choices=[tuple(v if i==j else 0 for i in range(4))
                     for j in range(4 if p%3==1 else 2)]
        if v==0:choices.append((0,0,0,0))
        options=sorted(set(tuple(p**n for n in c) for c in choices))
        bases=[tuple(x*y for x,y in zip(a,b)) for a,b in product(bases,options)]
    return bases

class ResidueTest:
    """Each bit is a pair (f,e) modulo p^j with at least one unit."""
    def __init__(self,m):
        self.m=m
        p,=factor(m)
        words=(m*m+7)//8
        raw=[[bytearray(words) for _ in range(m)] for _ in range(4)]
        for f,e in product(range(m),repeat=2):
            if f%p==0 and e%p==0:continue
            byte,bit=divmod(f*m+e,8)
            for col,v in zip(raw,forms(f,e)):col[v%m][byte]|=1<<bit
        self.byval=[[int.from_bytes(b,'little') for b in col] for col in raw]
        self.powers={pow(a,6,m) for a in range(m)}
        self.cache={}
    def mask(self,i,a):
        key=i,a%self.m
        if key not in self.cache:
            value=0
            for s in self.powers:value|=self.byval[i][(a*s)%self.m]
            self.cache[key]=value
        return self.cache[key]
    def permits(self,coeffs):
        bits=self.mask(0,coeffs[0])
        for i in (1,2,3):
            bits &= self.mask(i,coeffs[i])
            if not bits:return False
        return True

MODULI=[64,81,7,13,19,31,37,43,49,61,67,73,79,97,103,109,127,139,151,157,163,169,181,193,199,211,223,229,241,243,256,271,277,283,307,313,331,337,343,349,367,373,379,397]
def positive_tests():
    # Every actual difference, including nonprimitive pairs after normalizing,
    # supplies a factor allocation and a compatible residue pair.
    cases=set()
    for f in range(2,30):
        for e in range(1,f):
            g=gcd(f,e);F,E=f//g,e//g
            coeffs=tuple(__import__('math').prod(p**(v%6) for p,v in factor(t).items()) for t in forms(F,E))
            assert coeffs in allocations(f**6-e**6)
            cases.add(coeffs)
    for m in [8,9,13,49,64,81]:
        test=ResidueTest(m)
        assert all(test.permits(c) for c in cases)
    print('positive controls',len(cases),flush=True)

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('--out',type=Path,required=True);arg.add_argument('--max-entry',type=int,default=9)
    a=arg.parse_args();positive_tests()
    shapes=[s for s in combinations_with_replacement(range(1,a.max_entry+1),4) if gcd(*s)==1]
    cases={sum(i**6 for i in s):None for s in shapes}
    pending={k:allocations(k) for k in cases}
    traces={k:[len(v)] for k,v in pending.items()}
    for m in MODULI:
        test=ResidueTest(m)
        for k,v in pending.items():
            if not v:continue
            pending[k]=[c for c in v if test.permits(c)]; traces[k].append(len(pending[k]))
        print(m,sum(bool(v) for v in pending.values()),sum(map(len,pending.values())),flush=True)
    with a.out.open('w') as file:
        for s in shapes:
            k=sum(x**6 for x in s)
            print(json.dumps({'shape':s,'K':k,'counts':traces[k],'remaining':pending[k]}),file=file)
if __name__=='__main__':main()
