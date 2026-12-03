"""Sieve normalized slopes F/c using sums of two squares and affine reduction."""
from functools import cache
from math import gcd
from sympy import factorint
import sys

@cache
def local_table(p,q):
    sq={i*i%q for i in range(q)}; vals=[]
    for x in sq: vals.append((x,pow(x,3,q)))
    pairs={((a+b)%q,(aa+bb)%q) for a,aa in vals for b,bb in vals}
    return {((a+b)%q,(aa+bb)%q) for a,aa in pairs for b,bb in vals},sq

def locally(f,c,p,q):
    n=(f*f+c*c)%q; m=(f**6-2*c**6)%q
    allowed,squares=local_table(p,q)
    if p%4==1 and n%p in local_table(p,p)[1]: return True
    return (n,m) in allowed

def norm_ok(f,c):
    for m in [f*f-f*c+c*c,f*f+f*c+c*c]:
        if any(p%4==3 and e%2 for p,e in factorint(m).items()): return False
    return True

def main(h):
    from collections import Counter
    from pathlib import Path
    ct=Counter()
    with Path(f'slopes-{h}.txt').open('w') as out:
        for c in range(84,h+1,84):
            for f in range(c+1,h+1):
                if gcd(f,c)>1:continue
                ct['primitive']+=1; n=f*f+c*c;m=f**6-2*c**6
                if 9*m<n**3:continue
                ct['real']+=1
                if not all(locally(f,c,p,q) for p,q in [(2,64),(3,81),(7,49),(11,11),(19,19),(23,23),(31,31),(43,43),(47,47),(59,59),(67,67),(71,71),(79,79),(83,83),(103,103),(107,107),(127,127),(131,131),(139,139),(151,151),(5,25),(13,13),(17,17),(37,37)]):continue
                ct['finite']+=1
                if not norm_ok(f,c): continue
                ct['norm']+=1; print(f,c,file=out)
    print(dict(ct))
if __name__=='__main__':main(int(sys.argv[1]))
