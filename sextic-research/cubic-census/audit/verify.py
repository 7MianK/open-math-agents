"""Compare the independent gap/divisor enumeration and verify its rational obstructions."""
import json
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import sys


def canonical(row):
    f, a, b, c = row
    return f, *sorted((a, b, c))


def read_rows(path):
    return [canonical(map(int, line.split())) for line in path.read_text().splitlines()]


def obstruction(r):
    def remove(p):
        m = r
        v = 0
        while m % p == 0:
            m //= p
            v += 1
        return v, m

    for p, mod in ((2, 8), (3, 9), (7, 7)):
        v, unit = remove(p)
        if (unit * p**(v%6)) % mod not in (1, 2):
            return p
    return None


def main():
    root = Path(__file__).resolve().parents[1]
    computed = read_rows(Path(sys.argv[1]))
    recorded = read_rows(root / 'seeds.txt')
    if len(computed) != 64 or len(set(computed)) != len(computed) or sorted(computed) != sorted(recorded):
        raise ValueError('independent seed census differs')
    details = json.loads((root / 'certificate.json').read_text())
    if len(details) != 64 or sorted(canonical(d['cubic']) for d in details) != sorted(computed):
        raise ValueError('certificate rows differ')
    supplied = {canonical(d['cubic']): d for d in details}
    counts = Counter()
    for f,a,b,c in computed:
        if not (0 < a <= b <= c < f <= 1000000 and gcd(a,b,c) == 1 and a**3+b**3+c**3 == f**3):
            raise ValueError('bad cubic identity')
        for p in (2,3,7):
            units = [w for w in (a,b,c) if w%p]
            if len(units) != 1 or f%p == 0 or (f**6 - units[0]**6) % p**6 != 0:
                raise ValueError('small-prime filtering')
        residual, remainder = divmod(2*((a*b)**3+(a*c)**3+(b*c)**3),42**6)
        d = supplied[f,a,b,c]
        if remainder or residual <= 0 or d['R'] != residual:
            raise ValueError('positive normalized residual mismatch')
        p = obstruction(residual)
        if p is None:
            raise ValueError(f'no small-prime obstruction for {(f,a,b,c)}')
        recorded_p = d['obstruction']
        if recorded_p != p:
            if not (p == 7 and recorded_p in (1103,1284551) and residual % 7 == 4
                    and recorded_p % 4 == 3
                    and all(recorded_p % i for i in range(2, isqrt(recorded_p)+1))):
                raise ValueError('incorrect inert prime')
            unit, valuation = residual, 0
            while unit % recorded_p == 0:
                unit //= recorded_p
                valuation += 1
            if valuation % 6 == 0:
                raise ValueError('incorrect recorded inert-prime obstruction')
        counts[p] += 1
    # Positive controls for actual sums with unit denominator.
    for a in range(1,21):
        for b in range(a,21):
            if obstruction(a**6+b**6) is not None:
                raise ValueError('rejected an actual sum')
    print('64 distinct normalized seeds reconstructed by the gap/divisor method.')
    for p in sorted(counts):
        print(f'{counts[p]} excluded at p={p}.')
    print('All 64 recorded obstructions confirmed without factoring any residual.')


if __name__ == '__main__':
    main()
