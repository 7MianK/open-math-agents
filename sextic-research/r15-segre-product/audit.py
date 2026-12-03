"""Independent residue enumeration, trivial-scale controls and small exact census."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt
import re
import subprocess
import sys


def primes(n):
    return [p for p in range(2, n+1) if all(p%d for d in range(2,isqrt(p)+1))]


@cache
def factors(n):
    a = []
    p = 2
    while p*p <= n:
        while n % p == 0:
            a.append(p)
            n //= p
        p += 1 if p==2 else 2
    if n != 1:
        a.append(n)
    return tuple(a)


def normalized(d,p):
    v=0
    while d % p == 0:
        d//=p
        v+=1
    return v%6,d % ({2:8,3:9}.get(p,p))


def classes(p):
    # Work modulo 16 at 2 to retain three unit bits even when both inputs are odd.
    q={2:16,3:9}.get(p,p)
    mod={2:8,3:9}.get(p,p)
    units={pow(t,6,q) for t in range(q) if t%p}
    any_six={pow(t,6,q) for t in range(q)}
    one={normalized((a+b)%q,p) for a in units for b in any_six}
    return {((v+w)%6,u*z%mod) for v,u in one for w,z in one}


def small_local_classes():
    output={}
    for p in [2]+[q for q in primes(400) if q%4==3]:
        allowed=classes(p)
        if p in (2,3) or len(allowed)<p-1:
            output[p]=allowed
    assert set(output)=={2,3,7,19,31}
    for p,d in output.items():
        if p<10:
            print('p',p,'allowed (valuation mod 6, unit residue)',sorted(d))
        else:
            print('p',p,'excluded unit residues',sorted(set(range(1,p))-{u for _,u in d}))
    return output


def fac_delta(f,e):
    return Counter(factors(f-e)+factors(f+e)+factors(f*f-f*e+e*e)+factors(f*f+f*e+e*e))


def key(fa):
    return tuple(sorted((p,v%6) for p,v in fa.items() if v%6))


def main():
    programs=sys.argv[1:]
    local=small_local_classes()
    height=14
    limit=180
    shapes=[(u,v) for v in range(1,height+1) for u in range(1,v+1) if gcd(u,v)==1]
    shape_factors=[Counter(factors(u*u+v*v)+factors(u**4-u*u*v*v+v**4)) for u,v in shapes]
    shape_pairs={key(a+b) for a,b in combinations_with_replacement(shape_factors,2)}
    good=[]
    counts=Counter()
    for f in range(2,limit+1):
        for e in range(1,f):
            if gcd(f,e)>1:continue
            d=f**6-e**6
            fa=fac_delta(f,e)
            if all(normalized(d,p) in local[p] for p in (2,3,7)):
                counts['local237']+=1
                if all(v%6==0 for p,v in fa.items() if 11<=p<=211 and p%4==3):
                    counts['small_inert']+=1
            if all(v%6==0 for p,v in fa.items() if p%4==3) and all(normalized(d,p) in c for p,c in local.items()):
                good.append((f,e))
                counts['everywhere_local']+=1
            if key(fa) in shape_pairs: counts['hits']+=1
    assert good[0]==(109,84)
    if programs:
        result=subprocess.run([programs[0],str(height),'1',str(limit)],text=True,check=True,stdout=subprocess.PIPE).stdout
        report=dict(re.findall(r'(\w+)=(\d+)',result.splitlines()[-1]))
        for field in ('local237','small_inert','everywhere_local','hits'):
            assert int(report[field])==counts[field], (field,counts,report)
    a=2**6+11**6;b=9**6+13**6;scale=Fraction(7,5)
    target=scale**6*a*b
    assert target.denominator==1
    xs=[scale*i*j for i in (2,11) for j in (9,13)]
    assert sum(x**6 for x in xs)==target==71476452047882
    assert key(Counter(factors(a))+Counter(factors(b)))==key(Counter(factors(target.numerator)))
    print('independent ranges F<=180, shape height<=14',dict(counts),'exact hits',counts['hits'])
    print('first everywhere-locally-soluble endpoint',good[0],'factorization',sorted(fac_delta(*good[0]).items()))
    print('exact planted fractional quartet',*(str(x) for x in xs))


if __name__=='__main__':
    main()
