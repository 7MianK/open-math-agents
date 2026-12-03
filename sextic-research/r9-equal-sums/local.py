"""Exact local scalar classes for four sixth powers with equal pair sums."""
from itertools import combinations_with_replacement, permutations, product
from math import gcd, isqrt, prod

EXCEPTIONAL = (2, 3, 7, 23, 31, 43)


def split(n, p):
    assert n != 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v, n


def unit_table(p, modulus, unit_modulus):
    """Take any unit coordinate first and divide every coordinate by it."""
    sixths = [pow(i, 6, modulus) for i in range(modulus)]
    classes = {}
    for y, z in product(range(modulus), repeat=2):
        w = (-1-y-z) % modulus
        v, u = split((1+sixths[y]+sixths[z]+sixths[w]) % modulus, p)
        assert modulus % (p**v*unit_modulus) == 0
        classes.setdefault(v, set()).add(u % unit_modulus)
    return {k: sorted(v) for k, v in classes.items()}


def projective_zero(p):
    """Normalize one nonvanishing signed coordinate to one."""
    sixths = [pow(i, 6, p) for i in range(p)]
    for y, z in product(range(p), repeat=2):
        w = (-1-y-z) % p
        if (1+sixths[y]+sixths[z]+sixths[w]) % p == 0:
            if any(pow(t, 5, p) != 1 for t in (y,z,w)):
                return 1, y, z, w
    return None


def bad_primitive_values(p):
    """Allow every possible scaling of the normalized unit coordinate."""
    sixths = [pow(i, 6, p) for i in range(p)]
    primitive = {(1+sixths[y]+sixths[z]+sixths[(-1-y-z) % p]) % p
                 for y, z in product(range(p), repeat=2)}
    return {a * c % p for a in primitive for c in sixths[1:]}


def norm(i, j, k):
    """Multiplication by 1+zeta^i+zeta^j+zeta^k, basis 1,zeta,zeta²,zeta³."""
    columns = []
    for shift in range(4):
        v = [0]*5
        for index in (0, i, j, k):
            v[(index+shift) % 5] += 1
        columns.append([v[n]-v[4] for n in range(4)])
    def inversions(sigma):
        return sum(x > y for i,x in enumerate(sigma) for y in sigma[i+1:])
    return sum((-1)**inversions(sigma) * prod(columns[i][sigma[i]] for i in range(4))
               for sigma in permutations(range(4)))


def possible(k, p):
    v, unit = split(k,p)
    v %= 6
    if p==2:
        return unit % 8 in {1:(1,5),2:(1,5,7)}.get(v,())
    if p==3:
        return unit % 9 in {0:(2,4),1:(1,4,7)}.get(v,())
    if p==7:
        return v==0 and unit % 7 in (2,3,4)
    return v==0 if p in (23,31,43) else True


def crt(moduli, residues):
    m = prod(moduli)
    return sum(v*(m//q)*pow(m//q,-1,q) for q,v in zip(moduli,residues)) % m


def small_pairs(bound, primes=EXCEPTIONAL):
    """Exhaust primitive endpoint ratios up to bound, retaining the full local test."""
    moduli = (2**7,3**6,7**6)
    modulus = prod(moduli)
    roots = [[i for i in range(q) if pow(i,6,q)==1] for q in moduli]
    slopes = [crt(moduli,t) for t in product(*roots)]
    hits=[]
    for e in range(1,bound):
        if gcd(e,42) != 1:
            continue
        for slope in slopes:
            residue = e*slope % modulus
            for f in range(residue, bound+1, modulus):
                if e < f and gcd(e,f)==1:
                    k=f**6-e**6
                    if all(possible(k,p) for p in primes):
                        hits.append((f,e))
    return sorted(hits)


def verify():
    from collections import Counter
    primes = [p for p in range(5,401) if all(p%d for d in range(2,isqrt(p)+1))]
    bad = [p for p in primes if projective_zero(p) is None]
    assert bad == [7,23,31,43]
    print("primes 5..400 checked", len(primes), "without a smooth zero", bad)
    for p in (5,11,61):
        print("smooth zero",p,projective_zero(p))
    norms=Counter(abs(norm(i,j,k)) for i,j,k in combinations_with_replacement(range(5),3))
    print("absolute cyclotomic norms",dict(sorted(norms.items())))
    assert norms == {1:10,11:12,16:4,61:8,256:1}
    assert unit_table(2,32,8) == {1:[1,5],2:[1,5,7]}
    assert unit_table(3,27,9) == {0:[2,4],1:[1,4,7]}
    for p,q,t in ((2,32,8),(3,27,9)):
        print("unit table",p,unit_table(p,q,t))
    for p in bad:
        residues=bad_primitive_values(p)
        expected={2,3,4} if p==7 else set(range(1,p))
        assert residues==expected
        print("primitive residues",p,sorted(residues))
    for p in (23,43):
        sixths=[pow(i,6,p) for i in range(p)]
        witness=next(t for t in product(range(p),repeat=3)
                     if (1+sum(sixths[i] for i in t)) % p == 0)
        print("unrestricted smooth quartet for zero",p,(1,)+witness)
    for f,e,bad_prime in ((900421,362693,23),(461695,412609,43)):
        k=f**6-e**6
        assert [p for p in EXCEPTIONAL if not possible(k,p)] == [bad_prime]
        assert split(k,bad_prime)[0]==1
    from pathlib import Path
    hits=small_pairs(1_000_000)
    assert len(hits)==57 and hits[0]==(51437,20333)
    saved=[tuple(map(int,r.split())) for r in Path(__file__).with_name("endpoints.txt").read_text().splitlines()]
    assert hits==saved
    print("primitive positive endpoint pairs F<=1000000 passing every place",len(hits),"first",hits[0])
    M=prod(EXCEPTIONAL)
    D=8*9*7*23*31*43
    h=6**5*4890*M**6
    for k in range(12):
        f=1+h*(1+D*k)
        assert all(possible(f**6-1,p) for p in EXCEPTIONAL)
    print("infinite progression F = 1 + h*(1+D*k)",h,D)


if __name__ == '__main__':
    verify()
