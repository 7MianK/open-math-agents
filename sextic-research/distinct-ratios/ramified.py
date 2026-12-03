"""Local tests at prime divisors of the two cyclotomic coefficients."""
from math import isqrt,prod
import json
from pathlib import Path
from sympy import sqrt_mod

def test(B,C,ps):
    for p in ps:
        if p<=3:continue
        if B%p==0:
            # u/v is a square root of -1. V=3 v^4=C w^6.
            if pow((3*C)%p,(p-1)//2,p)!=1:return False
        elif C%p==0:
            # (u/v)^2 is a primitive sixth root; the two roots are inverses,
            # and 1+z and 1+1/z differ by a square.
            assert p%12==1
            z=(1+int(sqrt_mod(-3,p)))*pow(2,-1,p)%p
            assert (z*z-z+1)%p==0 and pow(z,(p-1)//2,p)==1
            if pow((1+z)*B%p,(p-1)//2,p)!=1:return False
    return True

factors={r:dict(zip(ps,ex)) for r,ps,ex in map(json.loads,Path('factors.jsonl').read_text().splitlines())}
remaining={}
for r,rows in json.loads(Path('all-scales-result.json').read_text())['survivors'].items():
    r=int(r)
    for B,C in rows:
        if isqrt(C)**2==C:
            # The rank-zero quartic only allows equal primitive bases, so r/2 must be a rational sixth power.
            if all((v-(1 if p==2 else 0))%6==0 for p,v in factors[r].items()) and 2 in factors[r]:
                raise RuntimeError('equal-base solution, reconstruct')
            continue
        if test(B,C,factors[r]):remaining.setdefault(r,[]).append((B,C))
print('remaining',len(remaining),remaining)
Path('ramified-result.json').write_text(json.dumps(remaining,indent=2)+'\n')
