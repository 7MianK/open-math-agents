"""Search F^6-U^6 = 42^6 ((1+k^6) a^6 + n), where n is an integer rational-pair sum."""
import argparse
import itertools
import json
import sys
from collections import Counter
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAIR_DIR = ROOT.parent / 'r13-rational-pairs'
sys.path.insert(0, str(PAIR_DIR))
from pairs import lattice, make

MOD = 42**6
NORM = [2, 65, 4097]


def sixth_root(n):
    if n < 1:
        return 0
    u = int(n ** (1/6))
    while (u+1)**6 <= n:
        u += 1
    while u**6 > n:
        u -= 1
    return u


def crm_roots():
    moduli = [2**6, 3**6, 7**6]
    roots = [[i for i in range(m) if pow(i, 6, m) == 1] for m in moduli]
    weights = [MOD//m * pow(MOD//m, -1, m) for m in moduli]
    result = sorted({sum(w*r for w, r in zip(weights, v)) % MOD for v in itertools.product(*roots)})
    assert len(result) == 144 and all(pow(r,6,MOD)==1 for r in result)
    return result


def recover(target, q, table, nmin, nmax):
    if target < nmin+q:
        return [], 0
    a = sixth_root((target-nmin)//q)
    hits = []
    tests = 0
    while a >= 1:
        rem = target - q*a**6
        if rem > nmax:
            break
        tests += 1
        if rem in table:
            hits.append((a, table[rem]))
        a -= 1
    return hits, tests


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--height', type=int, default=4000)
    p.add_argument('--denominator', type=int, default=100000)
    p.add_argument('--F', type=int, default=10000000)
    args = p.parse_args()
    source = PAIR_DIR / f'pairs-{args.height}-{args.denominator}.tsv'
    if source.exists():
        table = {n:(u,v,d) for n,u,v,d in (map(int,s.split()) for s in source.read_text().splitlines())}
    else:
        rows, _ = make(args.height, args.denominator)
        table = {n:(u,v,d) for n,u,v,d in rows}
        assert len(table) == len(rows)
    nmin, nmax = min(table), max(table)
    # Planted rational-pair control exercises all three norm coefficients.
    for q in NORM:
        hits, _ = recover(q*103327**6+nmin,q,table,nmin,nmax)
        assert (103327,table[nmin]) in hits
    roots = crm_roots()
    # A small nontrivial congruence-lattice control with distinct integer endpoints.
    f0 = next((f for f in range(43,50000) if gcd(f,42)==1 and any(0<(f*r%MOD)<f for r in roots)), None)
    assert f0 is not None
    expected = {(f*r%MOD,f) for f in range(1,f0+1) if gcd(f,42)==1 for r in roots if 0<(f*r%MOD)<f}
    actual = {(u,f) for r in roots for u,f in lattice(MOD,r,f0) if gcd(f,42)==1}
    assert expected==actual and expected
    count = Counter()
    answers = []
    for r in roots:
        # r=1 and -1 have no points when F < MOD/2 and 0<U<F.
        if r in (1,MOD-1) and 2*args.F < MOD:
            continue
        for u, f in lattice(MOD, r, args.F):
            if gcd(f,42) != 1:
                continue
            target, res = divmod(f**6-u**6, MOD)
            assert res == 0
            count['endpoint_pairs'] += 1
            for q in NORM:
                hits, n = recover(target,q,table,nmin,nmax)
                count[f'tests_{q}'] += n
                for a, (i,j,d) in hits:
                    k = {2:1,65:2,4097:4}[q]
                    bases = [d*u,42*d*a,42*k*d*a,42*i,42*j]
                    assert (d*f)**6 == sum(x**6 for x in bases)
                    answers.append([d*f,bases,q,d])
                    print('witness', answers[-1], flush=True)
    report = dict(Fmax=args.F, height=args.height, denominator=args.denominator,
                  rows=len(table), minimum=nmin, maximum=nmax, control=sorted(expected),
                  statistics=dict(count), answers=answers)
    outfile = ROOT/f'dictionary-{args.height}-{args.denominator}-{args.F}.json'
    outfile.write_text(json.dumps(report,indent=1)+'\n')
    print(report,flush=True)

if __name__=='__main__':
    main()
