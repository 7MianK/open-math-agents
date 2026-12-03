"""Recompute the census and the two finite searches. Build products are temporary."""
import argparse
from collections import Counter
from itertools import combinations_with_replacement, product
import json
from math import gcd
from pathlib import Path
import shlex
import os
import subprocess
import tempfile
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
PRIME_POWER = 31**6


def roots_of_one(p):
    roots = [0]
    modulus = 1
    for _ in range(6):
        roots = [
            x + j * modulus
            for x in roots for j in range(p)
            if pow(x + j * modulus, 6, p * modulus) == 1
        ]
        modulus *= p
    return roots


def lifted_ratios(limit):
    # Combine the independent unit congruences modulo 31^6 and 3^6.
    q = 3**6
    modulus = PRIME_POWER * q
    inverse = pow(PRIME_POWER, -1, q)
    roots = {
        a + PRIME_POWER * ((b-a)*inverse % q)
        for a in roots_of_one(31) for b in roots_of_one(3)
    }
    assert len(roots) == 36 and all(pow(r, 6, modulus) == 1 for r in roots)
    pairs = []
    for e in range(14, limit, 14):
        if gcd(e, 3*31) != 1:
            continue
        for r in roots:
            first = e + 1 + (r*e - e - 1) % modulus
            for f in range(first, limit+1, modulus):
                if gcd(f, 42) == gcd(f, e) == 1:
                    pairs.append((f, e))
    return sorted(pairs)


def floor_sixth_root(n):
    lo, hi = 0, 1
    while hi**6 <= n:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**6 <= n:
            lo = mid
        else:
            hi = mid
    return lo


class Case(NamedTuple):
    family: str
    f: int
    e: int
    scale: int
    divisor: int
    representative: int
    cap: int
    target: int


def make_cases():
    small = [
        (f, e) for f in range(1, 257) for e in range(14, f, 14)
        if gcd(f, 42) == gcd(f, e) == 1 and e % 3
        and pow(f, 6, 729) == pow(e, 6, 729)
    ]
    cases = []
    metadata = {}
    for family, pairs in [('small', small), ('lift', lifted_ratios(5_000_000))]:
        scales = range(4096, 8192) if family == 'small' else range(1, 129)
        ratios, excluded, rhs = [], [], []
        for f, e in pairs:
            reduced = delta = f**6 - e**6
            exponent = 0
            while reduced % 31 == 0:
                reduced //= 31
                exponent += 1
            if exponent % 6:
                excluded.append([f, e])
                continue
            divisor = 31**(exponent//6)
            accepted = []
            for h in scales:
                if gcd(h, 42*31) != 1:
                    continue
                target = reduced*h**6
                cap = floor_sixth_root(target)
                if family == 'lift' and cap > 2_000_000:
                    continue
                assert target*divisor**6 == delta*h**6
                assert cap**6 <= target < (cap+1)**6 and target < 2**128
                representative = f*h*pow(divisor, -1, 42**6) % (42**6)
                cases.append(Case(family, f, e, h, divisor, representative, cap, target))
                accepted.append(h)
                rhs.append(f*h)
            ratios.append([f, e, len(accepted)])
        metadata[family] = {
            'candidate_ratios': len(pairs), 'excluded_by_valuation': excluded,
            'ratios_and_scale_counts': ratios, 'cases': len(rhs),
            'min_rhs': min(rhs), 'max_rhs': max(rhs),
        }
    return cases, metadata


def independent_case():
    # Direct Python integer table in the original units. Use direct modular
    # testing of every free base and no CRT class generator.
    f, e, h, divisor = 2944541, 2930956, 1, 31
    raw = (f*h)**6 - (e*h)**6
    assert raw % divisor**6 == 0 and raw % divisor**7 != 0
    cap = floor_sixth_root(raw // divisor**6)
    common = [(42*divisor*i)**6 for i in range(1, cap//42 + 1)]
    pairs = {a+b for a, b in combinations_with_replacement(common, 2)}
    groups = {(2,): [], (7,): [], (2, 7): []}
    for x in range(1, cap+1):
        base = x*divisor
        mask = tuple(p for p in (2, 3, 7) if base % p)
        if mask in groups and all(pow(base, 6, p**6) == pow(f*h, 6, p**6) for p in mask):
            groups[mask].append(base**6)
    separate, coincident, matches = 0, 0, 0
    for a, b in product(groups[(2,)], groups[(7,)]):
        remainder = raw-a-b
        if remainder >= 2*common[0]:
            separate += 1
            matches += remainder in pairs
    for a in groups[(2, 7)]:
        remainder = raw-a
        if remainder >= 3*common[0]:
            coincident += 1
            matches += sum(remainder-c in pairs for c in common if c < remainder)
    return {
        'F': f, 'E': e, 'scale': h, 'distinct_pair_sums': len(pairs),
        'separate': separate, 'coincident': coincident, 'matches': matches,
    }


def run(args, cwd=None):
    return subprocess.run(args, check=True, text=True, stdout=subprocess.PIPE, cwd=cwd).stdout


def verify(temp):
    compiler = shlex.split(os.environ.get('CXX', 'g++'))
    for name in ['census31', 'search']:
        run(compiler + ['-O3', '-std=c++17', '-Wall', '-Wextra',
                        str(HERE/(name+'.cpp')), '-o', str(temp/name)])
        run([temp/name, '--self-test'])
    census = dict(token.split('=') for token in run([temp/'census31', '5000000']).split())
    cases, metadata = make_cases()
    input_file = temp/'cases.txt'
    input_file.write_text(''.join(' '.join(map(str, case))+'\n' for case in cases))
    output = run([temp/'search', input_file]).splitlines()
    if len(output) != len(cases)+1 or output[-1] != f'COMPLETE {len(cases)}':
        raise RuntimeError(f'Search stopped before the final marker: {output[-1:]}')
    counts = Counter()
    independent = independent_case()
    for case, line in zip(cases, output):
        row = line.split()
        if row[:5] != list(map(str, case[:5])) or row[5] != 'NONE':
            raise ValueError(f'Unexpected search result: {line}')
        separate, coincident, triple = map(int, row[6:])
        counts.update(separate_pairs=separate, coincident_candidates=coincident,
                      coincident_pairs=triple)
        if (case.f, case.e, case.scale) == (independent['F'], independent['E'], independent['scale']):
            assert (separate, coincident) == (independent['separate'], independent['coincident'])
    return {'census': {k: int(v) for k, v in census.items()}, 'finite_search': metadata,
            'cases': len(cases), 'witnesses': 0, 'counts': dict(counts),
            'independent_case': independent}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean-project', type=Path, help='mathlib project for the Lean proof')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='reverse-ratio-') as temp:
        results = verify(Path(temp))
    expected = json.loads((HERE/'results.json').read_text())
    if results != expected:
        raise SystemExit('Results differ from results.json:\n' + json.dumps(results, indent=2))
    print(f"Reproduced the ratio census and all {results['cases']:,} finite cases.")
    if args.lean_project:
        audit = run(['lake', 'env', 'lean', str(HERE/'FourMod31.lean')], cwd=args.lean_project)
        if "'Sextic.ReverseRatio.five_ratio_obstruction' depends on axioms: [propext, Classical.choice, Quot.sound]" not in audit:
            raise SystemExit(f'Unexpected Lean axiom audit:\n{audit}')
        print(audit.strip())


if __name__ == '__main__':
    main()
