"""Stronger finite-field test imposing six-fold contact on binary forms themselves."""

import argparse
from collections import Counter
from functools import cache
from math import comb
from check import POINTS, choices, extend, forbids_unit_values, monomials, representatives


def jet(d, t, k):
    if t == 7:
        return tuple(int(j == d - k) for j in range(d + 1))
    return tuple(comb(j, k) * pow(t, j - k, 7) % 7 if j >= k else 0 for j in range(d + 1))


@cache
def allowed(d, block, labels):
    # Eliminate A_i from the homogeneous contact equations on (A_i, F).
    zero = (0,) * (d + 1)
    rows = [jet(d, b, 0) + zero for b in POINTS if b not in block]
    for a, z in zip(block, labels):
        for k in range(6):
            v = jet(d, a, k)
            rows.append(tuple((-z * x) % 7 for x in v) + v)
    return [row[d + 1:] for pivot, row in extend((), rows) if pivot > d]


@cache
def basis_forces_zero_at(basis, d):
    for a in POINTS:
        if len(extend(basis, [monomials(a, d)])) == len(basis):
            return True
    return False


def surviving_patterns(d):
    for original, orbit in representatives():
        blocks = sorted(original, key=lambda b: (-len(b), b))

        def visit(i, basis, degree_basis, used):
            if i == len(blocks):
                yield tuple(zip(blocks, used)), orbit, degree_basis
                return
            for labels, extra in choices(blocks[i], d - 6):
                new = extend(basis, (row for _, row in extra))
                if forbids_unit_values(new):
                    continue
                next_basis = extend(degree_basis, allowed(d, blocks[i], labels))
                if basis_forces_zero_at(next_basis, d):
                    continue
                yield from visit(i + 1, new, next_basis, used + (labels,))

        yield from visit(0, (), (), ())


def controls():
    # F = A + L^7, where the nonzero values of A have exactly one support point.
    # The first pair is in ascending powers of X, for support at 0.
    # The second pair exchanges X and Y, testing the infinity chart.
    A = (6, 0, 0, 0, 0, 0, 1, 0)
    F = (6, 0, 0, 0, 0, 0, 1, 1)
    for a, x, y in [(0, A, F), (7, A[::-1], F[::-1])]:
        assert all((sum(v * w for v, w in zip(x, jet(7, b, 0))) % 7 != 0) == (b == a)
                   for b in POINTS)
        for row in allowed(7, (a,), (1,)):
            assert sum(v * w for v, w in zip(row, y)) % 7 == 0
        assert not basis_forces_zero_at(extend((), allowed(7, (a,), (1,))), 7)
        for k in range(6):
            assert sum((v - w) * z for v, w, z in zip(y, x, jet(7, a, k))) % 7 == 0
        assert all(sum(v * w for v, w in zip(y, jet(7, b, 0))) % 7 for b in POINTS)
    print('finite and infinite chart positive jet controls passed', flush=True)


def main():
    controls()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('degrees', nargs='*', default=[9, 10, 11], type=int)
    args = parser.parse_args()
    for d in args.degrees:
        counts = Counter()
        examples = []
        for pattern, orbit, basis in surviving_patterns(d):
            counts[d + 1 - len(basis)] += orbit
            if len(examples) < 2:
                examples.append(pattern)
        print(f'degree={d} surviving jet patterns by F-space dimension={dict(sorted(counts.items()))}', flush=True)
        if d <= 11:
            assert not examples


if __name__ == '__main__':
    main()
