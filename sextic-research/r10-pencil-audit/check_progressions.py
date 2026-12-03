"""Verify CRT data and find independent projective Hensel points at all small primes."""
import argparse
import json
import subprocess
import math
from collections import Counter
from functools import cache
from pathlib import Path
from sympy import primerange

BASE = Path(__file__).resolve().parent.parent
SMALL = set(primerange(2, 401))

def lines(path):
    return [json.loads(line) for line in path.read_text().splitlines()]

@cache
def good_fibres(p, cls):
    sixth_powers = {pow(w, 6, p) for w in range(1, p)}
    character_exponent = (p - 1) // math.gcd(6, p - 1)
    representative = next(i for i in range(1, p) if pow(i, character_exponent, p) == cls)
    units = {(representative * u) % p for u in sixth_powers}
    if 2 in units: # W is a unit at the point at infinity.
        return set(range(p))
    fifth = [pow(x, 5, p) for x in range(p)]
    sixth = [x * fifth[x] % p for x in range(p)]
    success = set()
    for s in range(p):
        for y in range(p - 1, -1, -1):
            x = (s - y) % p
            value = (1 + sixth[x] + sixth[y]) % p
            if value in units or (not value and fifth[x] != fifth[y]):
                success.add(s)
                break
    return success

def verify(n, factor_map, row, counts):
    assert n == row['n'] and n == math.prod(p**e for p, e in factor_map.items())
    t, m = row['t'], row['m']
    assert 0 <= t < m
    active = {p for p, e in factor_map.items() if e % 6}
    claimed = set(row['universal'])
    assert claimed <= SMALL - {2,3}
    m_check = 1
    for typ, p, mod, s, x in row['congruences']:
        assert p not in claimed
        claimed.add(p)
        e = factor_map.get(p, 0)
        assert t % mod == s and 0 <= x < mod
        m_check *= mod
        unit = n // p**e
        y = s - x
        f = x**6 + y**6 + 1
        if typ == 'wild':
            assert p in (2, 3)
            mod_power = 3 if p == 2 else 2
            assert mod == p**((e % 6) + mod_power)
            assert (f - p**(e % 6)*unit) % mod == 0
        elif typ == 'ram':
            assert p > 3 and mod == p and e % 6
            assert f % p == 0 and (x**5-y**5) % p
        else:
            assert typ == 'unit' and 3 < p <= 400 and mod == p and e % 6 == 0
            cls = pow(unit, (p-1)//math.gcd(6,p-1), p)
            assert s in good_fibres(p, cls)
        counts[typ] += 1
    assert claimed == SMALL | active and m == m_check
    for p in row['universal']:
        e = factor_map.get(p, 0)
        assert e % 6 == 0
        cls = pow(n // p**e, (p-1)//math.gcd(6,p-1), p)
        assert len(good_fibres(p, cls)) == p
        counts['universal'] += 1

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--gp', help='PARI/GP executable, to also prove all primes in input')
    gp = parser.parse_args().gp
    factors = lines(BASE / 'ternary-brauer-r8' / 'factors.jsonl')
    witnesses = lines(BASE / 'r10-linear-pencil' / 'progressions.jsonl')
    assert len(factors) == len(witnesses) == 437
    assert len({row[0] for row in factors}) == 437
    if gp:
        all_ps = sorted({p for n, ps, exps in factors for p in ps})
        code = f'pp={all_ps};print(sum(i=1,#pp,isprime(pp[i])));'
        result = subprocess.run([gp, '-fq'], input=code+'\n', text=True, capture_output=True, check=True)
        assert not result.stderr and int(result.stdout.strip()) == len(all_ps)
        print('proved distinct prime divisors:', len(all_ps))
    counts = Counter()
    for (n, p, e), row in zip(factors, witnesses, strict=True):
        assert len(p) == len(e) == len(set(p))
        verify(n, dict(zip(p, e)), row, counts)
    print(f'{len(factors)} factorizations, CRT residues and prime coverage verified')
    print(f'{dict(counts)}; {good_fibres.cache_info().currsize} distinct local unit twists')
    print('max modulus digits', max(len(str(row['m'])) for row in witnesses))

if __name__ == '__main__':
    main()
