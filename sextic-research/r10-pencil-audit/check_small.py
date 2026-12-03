"""Check every slope as a positive witness, independently of the search ordering."""
from collections import Counter
from math import gcd
from check_progressions import BASE, SMALL, good_fibres, lines

def main():
    factors = lines(BASE / 'ternary-brauer-r8' / 'factors.jsonl')
    rows = lines(BASE / 'r10-linear-pencil' / 'small.jsonl')
    assert len(rows) == len(factors) == 437
    counts = Counter()
    slopes = []
    entries = list(enumerate(zip(factors, rows, strict=True)))
    extra = (5, 18, [187, 1301115680780655738987])
    entries.append((5,(factors[5],extra)))
    for pos, (i, ((n, ps, es), (index, s, roots))) in enumerate(entries):
        assert index == i and s > 0
        is_control = pos == len(rows)
        if not is_control:
            slopes.append(s)
        factors_i = dict(zip(ps, es, strict=True))
        large = sorted(p for p, e in factors_i.items() if p > 400 and e % 6)
        assert len(large) == len(roots)
        for p, x in zip(large, roots, strict=True):
            y = s - x
            assert (1 + x**6 + y**6) % p == 0 and (x**5 - y**5) % p
            counts['large_ram'] += int(not is_control)
        for p in sorted(SMALL):
            e = factors_i.get(p, 0)
            unit = n // p**e
            if p <= 3:
                mod = p**((e % 6) + (3 if p == 2 else 2))
                target = (p**(e % 6) * unit) % mod
                if is_control and p == 2:
                    assert e == 1 and unit % 8 == 1  # projective point at infinity
                else:
                    assert any((1 + x**6 + (s-x)**6) % mod == target for x in reversed(range(mod)))
                counts['wild'] += int(not is_control)
            elif e % 6:
                assert any((1+x**6+(s-x)**6)%p == 0 and (x**5-(s-x)**5)%p for x in range(p))
                counts['small_ram'] += int(not is_control)
            else:
                assert (s % p) in good_fibres(p, pow(unit,(p-1)//gcd(6,p-1),p))
                counts['unit'] += int(not is_control)
    print('verified everywhere-soluble witnesses:', len(slopes))
    print('minimum, median, maximum of the supplied witnesses:', min(slopes),sorted(slopes)[len(slopes)//2],max(slopes))
    print(dict(counts))
    print('positive control: row 5 also has everywhere-soluble slope 18')

if __name__ == '__main__':
    main()
