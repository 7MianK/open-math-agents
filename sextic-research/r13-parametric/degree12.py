"""Exhaustive order-six coefficient test for degree twelve over F_7."""

from collections import Counter
from functools import cache
from itertools import product
from check import POINTS, extend, representatives
from jets import allowed, basis_forces_zero_at, jet

D = 12


def dot(x, y):
    return sum(a * b for a, b in zip(x, y)) % 7


@cache
def labels_for(n):
    candidates = ((1,) + rest for rest in product(range(1, 7), repeat=n-1))
    return [z for z in candidates if max(z.count(v) for v in z) <= 2]


def surviving_patterns():
    for original, orbit_size in representatives():
        blocks = sorted(original, key=lambda b: (-len(b), b))
        if len(blocks[0]) > 4:
            continue

        def visit(i, basis, used):
            if i == len(blocks):
                yield tuple(zip(blocks, used)), orbit_size, basis
                return
            for lab in labels_for(len(blocks[i])):
                new = extend(basis, allowed(D, blocks[i], lab))
                if not basis_forces_zero_at(new, D):
                    yield from visit(i+1, new, used+(lab,))

        yield from visit(0, (), ())


@cache
def a_map(block, labels):
    # Each visible coordinate is uniquely determined by F. Even a singleton has
    # seven exterior simple zeros and six contact conditions at its own point.
    zero = (0,) * (D+1)
    rows = [jet(D, b, 0) + zero for b in POINTS if b not in block]
    for a, z in zip(block, labels):
        for k in range(6):
            v = jet(D, a, k)
            rows.append(tuple((-z * x) % 7 for x in v) + v)
    reduced = dict(extend((), rows))
    assert all(i in reduced for i in range(D+1))
    return [tuple(-v % 7 for v in reduced[i][D+1:]) for i in range(D+1)]


def kernel(basis):
    rows = dict(basis)
    result = []
    for col in range(D+1):
        if col not in rows:
            v = [0] * (D+1)
            v[col] = 1
            for pivot, r in rows.items():
                v[pivot] = -r[col] % 7
            result.append(tuple(v))
    return result


def projective_vectors(dim):
    # Set the first nonzero component equal to one.
    for j in range(dim):
        for tail in product(range(7), repeat=dim-j-1):
            yield (0,)*j + (1,) + tail


def hidden_count(f_value, gap, inactive_count):
    return (6 * pow(f_value, 5, 7) * gap - inactive_count) % 7


def controls():
    # At 0 the active coordinate equals 1, the visible inactive coordinate is t,
    # and F=1+ct^6. For c=6 exactly zero hidden simple zeros are needed. For
    # c=5 exactly one is needed. Exchange X,Y to check both affine charts.
    for c, expected in [(6, 0), (5, 1)]:
        f = [1] + [0] * 5 + [c] + [0] * 6
        active = [1] + [0] * 12
        inactive = [0, 1] + [0] * 11
        for a, x, y, z in [(0, f, active, inactive), (7, f[::-1], active[::-1], inactive[::-1])]:
            assert all(dot(jet(D, a, k), x) == dot(jet(D, a, k), y) for k in range(6))
            gap = (dot(jet(D, a, 6), x) - dot(jet(D, a, 6), y)) % 7
            needed = hidden_count(dot(jet(D, a, 0), x), gap, int(dot(jet(D, a, 1), z) != 0))
            assert needed == expected
    print('order-six coefficient controls passed in both charts', flush=True)


def check(pattern, basis, counts):
    f_base = kernel(basis)
    groups = [b for b, _ in pattern]
    labels = {a: z for b, zs in pattern for a,z in zip(b,zs)}
    indices = [next(i for i,b in enumerate(groups) if a in b) for a in POINTS]
    a_bases = [[[dot(row, f) for row in a_map(b, zs)] for f in f_base] for b,zs in pattern]
    hidden = 5-len(groups)
    assert hidden in (0, 1)
    tests = []
    for a, i in zip(POINTS, indices):
        fv = [dot(jet(D,a,0), f) for f in f_base]
        gap = [(dot(jet(D,a,6), f)-labels[a]*dot(jet(D,a,6), val)) % 7
               for f,val in zip(f_base, a_bases[i])]
        inactive = [[dot(jet(D,a,1), v) for v in base] for j,base in enumerate(a_bases) if j != i]
        tests.append((fv, gap, inactive))
    for w in projective_vectors(len(f_base)):
        counts['projective F candidates'] += 1
        for fv, gap, inactive in tests:
            fa = dot(fv, w)
            if not fa:
                break
            remaining = hidden_count(fa, dot(gap, w), sum(dot(v, w) != 0 for v in inactive))
            if remaining > hidden:
                break
        else:
            counts['passing all eight order-six coefficients'] += 1


def main():
    controls()
    counts=Counter()
    for pattern, orbit, basis in surviving_patterns():
        counts['representative label patterns'] += 1
        counts['patterns before projective symmetry'] += orbit
        check(pattern,basis,counts)
    for key in ['representative label patterns', 'patterns before projective symmetry',
                'projective F candidates', 'passing all eight order-six coefficients']:
        print(f'{key}={counts[key]}', flush=True)
    assert not counts['passing all eight order-six coefficients']


if __name__ == '__main__':
    main()
