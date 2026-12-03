"""Check two odd-prime cube-class supports in cyclotomic coefficient rows."""
from functools import cache
from math import gcd
from pathlib import Path
import json
import sys


@cache
def odd_cube_support(n):
    """Odd primes p with v_p(n) nonzero modulo three, for a positive integer."""
    if n <= 0:
        raise ValueError("positive input required")
    while n % 2 == 0:
        n //= 2
    support = set()
    p = 3
    while p*p <= n:
        if n % p == 0:
            v = 0
            while n % p == 0:
                n //= p
                v += 1
            if v % 3:
                support.add(p)
        p += 2
    if n > 1:
        support.add(n)
    return frozenset(support)


def accepts(c):
    m, n, a, b = c             # f-e, f+e, Φ₃(f,e), Φ₆(f,e)
    minus = odd_cube_support(m*a)
    plus = odd_cube_support(n*b)
    return bool(minus and plus and minus.isdisjoint(plus))


def main():
    # Positive controls cover every primitive difference below the stated value.
    checks = 0
    for f in range(2, 81):
        for e in range(1, f):
            if gcd(f,e) != 1:
                continue
            forms = (f-e, f+e, f*f+f*e+e*e, f*f-f*e+e*e)
            if not accepts(forms) or len(odd_cube_support(f**6-e**6)) < 2:
                raise ValueError(f'excluded actual difference {(f,e)}')
            checks += 1
    print(f"{checks} primitive positive differences with f <= 80 passed.")
    if len(sys.argv) == 1:
        return
    rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()]
    nrows = sum(len(r['remaining']) for r in rows)
    survivors = sum(accepts(c) for r in rows for c in r['remaining'])
    raw = sum(len(odd_cube_support(r['K'])) < 2 for r in rows)
    print(f"{len(rows)} quartet shapes, {raw} excluded by the support of K alone.")
    print(f"{nrows} surviving coefficient rows before the two-column test, {survivors} after.")


if __name__ == '__main__':
    main()
