"""Recheck all factor-allocation obstructions using full primitive affine residue planes."""
import json
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path
from sympy import sqrt_mod

ROOT = Path(__file__).resolve().parent.parent


@lru_cache(None)
def all_pairs(p, e):
    m = p**e
    values = set()
    for u, v in product(range(m), repeat=2):
        if u % p or v % p:
            values.add(((u*u+v*v) % m, (u**4-(u*v)**2+v**4) % m))
    return values, {u**6 % m for u in range(m)}


def allowed(fac):
    forced = prod(p**v for p, v in fac if p % 12 != 1)
    optional = [p**v for p, v in fac if p % 12 == 1]
    return {(forced*prod(t for t, side in zip(optional, pattern) if side),
             prod(t for t, side in zip(optional, pattern) if not side))
            for pattern in product((False, True), repeat=len(optional))}


def verify(a, b, cert, n):
    kind = cert[0]
    if kind == 'quartic-square':
        assert isqrt(b)**2 == b and n != 2
    elif kind == 'left':
        p = cert[1]
        assert a % p == 0 and pow(3*b, (p-1)//2, p) == p-1
    elif kind == 'right':
        p = cert[1]
        assert b % p == 0 and p % 12 == 1
        for root in sqrt_mod(-3, p, all_roots=True):
            v = (3+root) * pow(2, -1, p) % p
            assert pow(v*a, (p-1)//2, p) == p-1
    else:
        assert kind == 'chart'
        p, e = cert[1:]
        m = p**e
        values, sixth = all_pairs(p, e)
        aunits = {a*u % m for u in sixth}
        bunits = {b*u % m for u in sixth}
        assert all(x not in aunits or y not in bunits for x, y in values)


def run(label='65k'):
    source = {}
    for line in (ROOT / f'descent-{label}.jsonl').open():
        record = json.loads(line)
        t = record['target']
        if t[0] > 0 and any(w is None for _, _, w in record.get('classes', [])):
            source[tuple(t)] = [(p, v%6) for p, v in record['fac'] if v%6]
    last = set()
    nt = branches = absent = 0
    for line in (ROOT / f'factor-split-{label}.jsonl').open():
        t, rows = json.loads(line)
        if t[0] < 0:
            continue
        nt += 1
        branches += len(rows)
        fs = source.pop(tuple(t))
        n = prod(p**v for p, v in fs)
        choices = allowed(fs)
        assert len(choices) == len(rows) and choices == {(a, b) for a, b, w in rows}
        for a, b, w in rows:
            if w is None:
                last.add((tuple(t), a, b))
            else:
                verify(a, b, w, n)
                absent += 1
    assert not source
    path = ROOT / f'joint-{label}.jsonl'
    if not path.is_file():
        assert label == '20k' and not last
    final = {(tuple(t), a, b)
             for line in (path.open() if path.is_file() else ())
             for t, rows in [json.loads(line)] if t[0] > 0 for a, b, _, _ in rows}
    assert last == final
    print('shell targets, factor allocations, excluded, reaching last stage:',
          nt, branches, absent, len(final))


if __name__ == '__main__':
    run()
