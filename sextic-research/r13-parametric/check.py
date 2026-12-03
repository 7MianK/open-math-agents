"""Necessary finite-field contact conditions on P^1(F_7), checked exhaustively."""

import argparse
from collections import Counter
from functools import cache
from itertools import permutations, product

P = 7
POINTS = tuple(range(8))  # 0..6 denote (t,1), and 7 denotes (1,0).


def normalized(row, pivot):
    inverse = pow(row[pivot], -1, P)
    return tuple(x * inverse % P for x in row)


def extend(basis, rows):
    """Canonical row space, represented by (pivot, normalized row) pairs."""
    basis = dict(basis)
    for row in rows:
        for pivot in sorted(basis):
            if row[pivot]:
                coeff = row[pivot]
                row = tuple((x - coeff * y) % P for x, y in zip(row, basis[pivot]))
        pivot = next((j for j, x in enumerate(row) if x), None)
        if pivot is None:
            continue
        row = normalized(row, pivot)
        for col, old in basis.items():
            if old[pivot]:
                basis[col] = tuple((x - old[pivot] * y) % P for x, y in zip(old, row))
        basis[pivot] = row
    return tuple(sorted(basis.items()))


def projectivities():
    group = set()
    for a, b, c, d in product(range(P), repeat=4):
        if (a * d - b * c) % P == 0:
            continue
        perm = []
        for t in POINTS:
            x, y = (a, c) if t == 7 else (a * t + b, c * t + d)
            perm.append(x * pow(y % P, -1, P) % P if y % P else 7)
        group.add(tuple(perm))
    assert len(group) == 336
    return group


def partitions():
    blocks = []

    def visit(pos):
        if pos == 8:
            if len(blocks) >= 2:
                yield tuple(sorted(tuple(b) for b in blocks))
            return
        for block in blocks:
            if len(block) < 6:
                block.append(pos)
                yield from visit(pos + 1)
                block.pop()
        if len(blocks) < 5:
            blocks.append([pos])
            yield from visit(pos + 1)
            blocks.pop()

    yield from visit(0)


def representatives():
    all_parts = set(partitions())
    unseen = set(all_parts)
    maps = projectivities()
    while unseen:
        blocks = min(unseen)
        orbit = {tuple(sorted(tuple(sorted(perm[x] for x in block)) for block in blocks))
                 for perm in maps}
        assert orbit <= all_parts
        unseen.difference_update(orbit)
        yield blocks, len(orbit)


def monomials(t, e):
    if t == 7:
        return tuple(int(j == e) for j in range(e + 1))
    return tuple(pow(t, j, P) for j in range(e + 1))


@cache
def parity_checks(a, e):
    """Dual of values of a degree-e form on the seven points other than a."""
    used = [t for t in POINTS if t != a]
    rows = list(zip(*(monomials(t, e) for t in used)))
    reduced = dict(extend((), rows))
    checks = []
    for free in set(range(7)) - reduced.keys():
        row = [0] * 8
        row[used[free]] = 1
        for pivot, coeffs in reduced.items():
            row[used[pivot]] = -coeffs[free] % P
        checks.append(tuple(row))
    assert len(checks) == 6 - e
    return checks


@cache
def choices(block, e):
    # Independently scale each A_i by a sixth root of unity to set its first label to 1.
    options = []
    for tail in permutations(range(2, P), len(block) - 1):
        labels = dict(zip(block, (1,) + tail))
        rows = []
        for a in block:
            for check in parity_checks(a, e):
                row = list(check)
                for b in block:
                    row[b] = row[b] * (1 - labels[a] * pow(labels[b], -1, P)) % P
                rows.append(tuple(row))
        options.append((tuple(labels.values()), extend((), rows)))
    return options


def forbids_unit_values(basis):
    # A standard unit vector in the row space forces a coordinate F(a)=0.
    return any(sum(x != 0 for x in row) == 1 for _, row in basis)


def check_degree(e, reps):
    counts = Counter()
    examples = []
    for original, orbit in reps:
        blocks = sorted(original, key=lambda b: (-len(b), b))

        def visit(i, basis, used):
            if i == len(blocks):
                counts['remaining_labelled_partitions'] += orbit
                if len(examples) < 3:
                    examples.append((tuple(zip(blocks, used)), basis))
                return
            for labels, extra in choices(blocks[i], e):
                new = extend(basis, (row for _, row in extra))
                if not forbids_unit_values(new):
                    visit(i + 1, new, used + (labels,))

        visit(0, (), ())
    print(f'degree={6 + e} surviving necessary patterns={counts["remaining_labelled_partitions"]}', flush=True)
    return examples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--degrees', default='6,7,8')
    args = parser.parse_args()
    reps = list(representatives())
    print(f'PGL2 orbits={len(reps)} partitions={sum(n for _, n in reps)}', flush=True)
    for d in map(int, args.degrees.split(',')):
        assert 6 <= d <= 11
        examples = check_degree(d - 6, reps)
        if d <= 8:
            assert not examples


if __name__ == '__main__':
    main()
