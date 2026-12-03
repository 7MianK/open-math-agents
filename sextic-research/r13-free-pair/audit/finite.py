"""Verify the two local descriptions by exhaustive residue enumeration below 400."""
from math import isqrt


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def wild_classes(p, modulus):
    classes = set()
    for a in range(modulus):
        for b in range(modulus):
            if a % p == b % p == 0:
                continue
            n = a**6 + b**6
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            classes.add((e, n % (8 if p == 2 else 9)))
    return sorted(classes)


if __name__ == '__main__':
    two = wild_classes(2, 16)
    three = wild_classes(3, 9)
    assert two == [(0, 1), (1, 1), (1, 5)]
    assert three == [(0, 1), (0, 2)]
    print('2-adic, 3-adic primitive classes:', two, three)
    for p in range(5, 400):
        if not prime(p):
            continue
        powers = {pow(a, 6, p) for a in range(1, p)}
        direct = {(x + y) % p for x in powers for y in powers | {0}}
        normalized = {a * (1 + b) % p for a in powers for b in powers | {0}}
        assert direct == normalized
        if p % 4 == 1:
            assert 0 in direct
        else:
            assert 0 not in direct
            if len(direct) != p-1:
                print('unit residue restriction', p, len(direct), p-1)
