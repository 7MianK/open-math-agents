from functools import cache
from math import gcd
from sympy import primerange
from seeds import ROOT, valuation
import json
@cache
def six(m):
    s={pow(i,6,m) for i in range(m)}
    return s
def soluble(m,S,T):
    p6=six(m);a={S*x%m for x in p6};b={T*x%m for x in p6}
    return (any((1+u)%m in b for u in a)
       or any((S+u)%m in b for u in p6)
       or any((T-u)%m in p6 for u in a))
def main():
    rows=json.loads((ROOT/'viable.json').read_text());kept=[]
    for r in rows:
        k,a,b,f,S,T,c,ok=r
        if all(soluble(m,S,T) for m in [2**9,3**6,7**3,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223,229,241,271,277,283,307,313,331,337,349,367,373,379,397]):kept.append(r)
    (ROOT/'screened.json').write_text(json.dumps(kept,separators=(',',':'))+'\n')
    print(len(kept),[r[:4] for r in kept[:20]])
if __name__=='__main__':main()
