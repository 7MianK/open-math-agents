"""Prepare all admissible affine roots of the original target at twist primes."""
from field_data import ROOT
from directions import masks
import json,sys
s=json.loads((ROOT/'fields.json').read_text());i=int(sys.argv[1]);n,k,_=s['rows'][i]
ps=[p for p in s['factors'][str(k)] if p>3]
assert k<2**64 and k==__import__('math').prod(ps)
for m in (2,3):
    rs={p:s['roots'][str(m)][str(p)] for p in ps}
    finite=[(M,r) for den,M,r in masks(ps,rs) if den==1]
    for M,r in finite:print(i,m,k,M,r)
# Two independent planted points, one ordinary affine x=3/5 (square denominator via multiplication), one AP.
for i,m,a,b in [(3821,2,1,4),(3821,3,4,1),(3824,2,12201,6715)]:
    if __import__('math').isqrt(b)**2!=b:continue
    n,k,_=s['rows'][i]
    M=k//__import__('math').gcd(k,6)
    assert __import__('math').gcd(b,M)==1
    print(i,m,k,M,a*pow(b,-1,M)%M)
