"""Independent local classification and reconstruction of the normalized list."""
from functools import cache
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]

def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))

def split(n,p):
    e=0
    while n%p==0:
        e+=1;n//=p
    return e,n

@cache
def primitive_residues(p,m):
    # The first coordinate is a unit; permutations give every primitive value.
    units={pow(a,6,m) for a in range(m) if a%p}
    allpowers={pow(a,6,m) for a in range(m)}
    pairs={(u+v)%m for u,v in product(units,allpowers)}
    return {(v+w)%m for v,w in product(pairs,allpowers)}

def check():
    primes=[p for p in range(5,401) if prime(p)]
    aniso=[p for p in primes if 0 not in primitive_residues(p,p)]
    assert aniso==[7,31,67,79,139,223]
    tests=[(2,8),(3,9)]+[(p,p) for p in aniso]
    def allowed(n, moduli=tests):
        for p,m in moduli:
            e,u=split(n,p)
            if pow(p,e%6,m)*u%m not in primitive_residues(p,m):return False
        return True
    reference=json.loads((ROOT/'five-million.json').read_text()); bound=reference['bound']; rows=[]
    split_pairs=0;integer_count=0;small_count=0;possible_without_v7=0
    # Relax all parity and 7-adic exponent shortcuts; reimpose only gcd and
    # integrality on the actual target R / 42^6, then apply primitive local tests.
    for A in range(7**6,bound+1,7**6):
        for B in range(3**5,bound-A+1,3**5):
            if gcd(A,B)!=1:continue
            f=A+B
            if f%2 and split(A,7)[0]%6==0:split_pairs+=1
            n,r=divmod(f**6-A**6-B**6,42**6)
            if r:continue
            if f%2 and split(A,7)[0]%6==0:integer_count+=1
            possible_without_v7+=1
            if allowed(n,tests[:3]):small_count+=1
            if allowed(n):rows.append([f,A,B,n])
    rows.sort()
    assert rows==reference['rows'] and len(rows)==437
    assert (split_pairs,integer_count,small_count)==(99572,11253,746)
    valid=[(1,1,1),(63,64,65),(127,127,128),(900,1100,1300)]
    for x,y,z in valid:
        n=x**6+y**6+z**6
        for scale in [1,2,3,7,13,14,31,223]:assert allowed(n*scale**6)
    print('Anisotropic primes 5..400:',aniso)
    print('Primitive residue sets mod 8,9:',sorted(primitive_residues(2,8)),sorted(primitive_residues(3,9)))
    print('All',len(rows),'rows agree after removing parity and 7-adic valuation shortcuts; relaxed integral count',possible_without_v7)
    print('Original split, integral, and local 2/3/7 counts',split_pairs,integer_count,small_count)
    print('32 planted triple/scale local checks passed.')
if __name__=='__main__':check()
