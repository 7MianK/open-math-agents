"""Certify which common sums pass the p=3 mod 4 binary norm condition."""
from functools import cache
from math import gcd,isqrt,prod
from pathlib import Path
import json
from linked import identities
ROOT=Path(__file__).resolve().parent
EXTRA=((1,132,133),(71,92,147))

def main():
    doc=json.loads((ROOT/'common-factors.json').read_text());cert=doc['prime_certificates']
    @cache
    def prime(p):
        if p<=10**6:return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
        g,fs=cert[str(p)]
        if any(not 2<=q<p or e<1 or not prime(q) for q,e in fs):return False
        return prod(q**e for q,e in fs)==p-1 and pow(g,p-1,p)==1 and all(gcd(pow(g,(p-1)//q,p)-1,p)==1 for q,e in fs)
    sums=[sum(x**6 for x in a) for a,b in identities()+[EXTRA]];assert len(set(sums))==547
    flagged=[]
    for s,fs in doc['sums']:
        assert len(set(q for q,e in fs))==len(fs) and all(prime(q) and e>=1 for q,e in fs)
        assert prod(q**e for q,e in fs)==s
        bad=next((q for q,e in fs if q%4==3 and e%6),None)
        if bad:flagged.append(s)
    assert [s for s,fs in doc['sums']]==sums and len(flagged)==466
    print('547 distinct common sums fully factored with verified primes; 466 forbid every ratio of binary sums of sixth powers, 81 pass this factor test.')
if __name__=='__main__':main()
