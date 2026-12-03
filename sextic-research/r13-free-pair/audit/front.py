"""Verify Gaussian factor allocations and each recorded obstruction on the outer shell."""
from collections import Counter
from functools import lru_cache
from math import gcd, prod
from pathlib import Path
import json
from sympy import factorint, isprime

ROOT = Path(__file__).resolve().parent.parent


@lru_cache(None)
def check_prime(p):
    if p < 2**64:
        assert isprime(p)
        return
    # Lucas' criterion with a certified complete factorization of p-1.
    fs = factorint(p-1)
    assert prod(q**v for q, v in fs.items()) == p-1
    for q in fs:
        check_prime(q)
        for a in range(2, p):
            if pow(a,p-1,p) == 1 and gcd(pow(a,(p-1)//q,p)-1,p) == 1:
                break
        else:
            raise AssertionError(p)


@lru_cache(None)
def local_data(p, e):
    m = p**e
    cubes = {pow(x, 3, m) for x in range(m)}
    def binary_six(x, y):
        a = x**6 - 15*x**4*y**2 + 15*x**2*y**4 - y**6
        b = 6*x**5*y - 20*x**3*y**3 + 6*x*y**5
        return a % m, b % m
    values = {binary_six(1, y) for y in range(m)}
    values.update(binary_six(x, 1) for x in range(0, m, p))
    return cubes, tuple(values)


@lru_cache(None)
def chart(p, e, a, b):
    cubes, values = local_data(p, e)
    m = p**e
    return all((a*x-b*y) % m not in cubes or (a*y+b*x) % m not in cubes
               for x, y in values)


def run(label='65k'):
    with (ROOT / f'targets-{label}.txt').open() as f:
        targets = Counter(tuple(map(int, row.split())) for row in f)
    counts = Counter()
    survivors = set()
    for row in (ROOT / f'descent-{label}.jsonl').open():
        entry = json.loads(row)
        target = tuple(entry['target'])
        if target[0] < 0:
            continue
        counts['targets'] += 1
        assert targets[target] == 1
        del targets[target]
        fac = entry['fac']
        assert len({p for p, v in fac}) == len(fac)
        for p, v in fac:
            check_prime(p)
            assert v > 0
        assert prod(p**v for p, v in fac) == target[-1]
        fs = {p:v % 6 for p,v in fac if v % 6}
        if 'inert' in entry:
            p = entry['inert']
            assert p in fs and (p % 4 == 3 or (p == 2 and fs[p] > 1))
            counts['inert'] += 1
            continue
        assert all(p % 4 == 1 or (p == 2 and fs[p] == 1) for p in fs)
        required = 2**sum(p != 2 for p in fs)
        n = prod(p**v for p, v in fs.items())
        orbits = set()
        retained = False
        for a, b, w in entry['classes']:
            assert a*a+b*b == n and gcd(a, b) == 1
            orbits.add(min((a,b),(-b,a),(-a,-b),(b,-a)))
            if w is None:
                retained = True
            elif w[0] == 'ram':
                p = w[1]
                assert p % 12 == 1 and p in fs and a % p != 0
                # The conjugate embedding gives 2a, because the first vanishes.
                assert pow(a, (p-1)//3, p) != 1
                counts['ram certificates'] += 1
            else:
                what, p, e = w
                check_prime(p)
                assert what == 'chart' and chart(p, e, a % p**e, b % p**e)
                counts['chart certificates'] += 1
        assert len(entry['classes']) == len(orbits) == required
        if retained:
            survivors.add(target)
    assert not targets
    split = {tuple(t) for row in (ROOT / f'factor-split-{label}.jsonl').open()
             for t, allocations in [json.loads(row)] if t[0] > 0}
    assert split == survivors
    print(dict(counts))
    print('Gaussian survivors passed to the rational-factor stage:', len(split))


if __name__ == '__main__':
    run()
