"""Verify both residual exclusions using integer arithmetic and elementary primality certificates."""
import json
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
proofs = json.loads((HERE / "pratt.json").read_text())
@cache
def verify_prime(n):
    if n == 2:
        return True
    row = proofs[str(n)]
    fs = {int(p):e for p,e in row["factors"].items()}
    assert all(1 < p < n and e > 0 and verify_prime(p) for p, e in fs.items())
    assert prod(p**e for p,e in fs.items()) == n - 1
    a = row["generator"]
    assert pow(a,n-1,n) == 1
    for p in fs:
        assert gcd(pow(a,(n-1)//p,n) - 1, n) == 1
    return True

def mul(u,v):
    a,b=u;c,d=v
    return a*c-b*d,a*d+b*c

def sixth(z):
    a=mul(mul(z,z),z)
    return mul(a,a)

def mod9(z): return tuple(v%9 for v in z)

units = {mod9(sixth(z)) for z in product(range(9),repeat=2)
         if any(x%3 for x in z)}
cubes = {pow(x,3,9) for x in range(9)}
assert units == {(1,0),(8,0),(0,1),(0,8)}
assert cubes == {0,1,8}
rows = {
    4303542985628596875601011963477989089346:
        [(1,1),(44122905903463541628,14315748930754568983)],
    33401102435885368531191084049964231926544809:
        [(36,19),(131152934708720332176,54373551623327502919)],
}
assert set(rows) == set(map(int,json.loads((HERE.parent / "ramified-result.json").read_text())))
for r, fs in rows.items():
    ps = [a*a+b*b for a,b in fs]
    assert len(ps) == len(set(ps)) and prod(ps)==r and all(map(verify_prime,ps))
    residues = []
    for signs in product((-1,1),repeat=len(fs)):
        delta = (1,0)
        for (a,b),sign in zip(fs,signs):
            delta = mul(delta,(a,b*sign))
        residues.append(mod9(delta))
        for unit in units:
            assert not all(v in cubes for v in mod9(mul(unit,delta)))
    print(f"R={r}; norm primes={ps}; coefficient residues={residues}; excluded")
