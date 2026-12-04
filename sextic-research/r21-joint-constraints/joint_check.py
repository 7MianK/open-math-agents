"""Exact three-edge class constraints. Standard library only; no height bound.

A rejection is valid only after the explicit anisotropy/unit checks below.
Labels are fixed global rational sixth-power classes, not reselected per prime.
"""
from itertools import combinations, combinations_with_replacement, product
from math import gcd
import json
from pathlib import Path

N = 728612513063084247611259
LABELS = (117650, 48817442)
PRIMES = (31, 79)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, __import__('math').isqrt(p) + 1))


def local_table(n, p):
    assert prime(p) and p > 3 and n % p
    roots = {pow(x, 6, p): x for x in range(p-1, -1, -1)}
    h = set(roots)
    # Needed for rational denominators: no nontrivial point at infinity.
    assert not any((-a-b) % p in h for a in h for b in h if a or b)
    unit = h - {0}
    classes = {a: min(a*b % p for b in unit) for a in range(p)}
    points = [(a, b, (n-a-b) % p) for a in sorted(h) for b in sorted(h)
              if (n-a-b) % p in h]
    triples = {tuple(sorted(classes[s % p] for s in (a+b, a+c, b+c)))
               for a, b, c in points}
    return roots, classes, points, triples


def allowed_assignments(n, labels, p):
    roots, classes, points, triples = local_table(n, p)
    assert all(label % p for label in labels)
    result = set()
    for ids in combinations_with_replacement(range(len(labels)), 3):
        for a, b, c in points:
            sums = (a+b, a+c, b+c)
            # A zero pair sum admits a zero scale for ANY unit label.
            if all((s * pow(labels[i], -1, p)) % p in roots for s, i in zip(sums, ids)):
                result.add(ids)
                break
    return result


def witness(n, labels, ids, p, values):
    x, y, z, k, l, m = values
    assert (x**6+y**6+z**6-n) % p == 0
    assert all((s-labels[i]*scale**6) % p == 0
               for s, i, scale in zip((x**6+y**6,x**6+z**6,y**6+z**6),ids,(k,l,m)))
    # Minor using columns x,k,l,m; independent scale columns.
    minor = 6*x**5
    for i, scale in zip(ids, (k, l, m)):
        minor *= -6*labels[i]*scale**5
    assert minor % p
    return minor % p


def non6_graph_bipartite(edge_factors, vertices):
    """Necessary only: maps edge (i,j) to valuations of its GLOBAL class."""
    primes = {p for fac in edge_factors.values() for p in fac if p != 2}
    for p in primes:
        graph = {i: [] for i in range(vertices)}
        for (i, j), fac in edge_factors.items():
            if fac.get(p, 0) % 6:
                graph[i].append(j); graph[j].append(i)
        colors = {}
        for i in graph:
            if i in colors: continue
            colors[i] = 0; stack = [i]
            while stack:
                v = stack.pop()
                for w in graph[v]:
                    if w in colors and colors[w] == colors[v]: return False
                    if w not in colors:
                        colors[w] = 1-colors[v]; stack.append(w)
    return True


def trial_factors(n):
    fac = {}; d = 2
    while d*d <= n:
        while n % d == 0:
            fac[d] = fac.get(d,0)+1; n //= d
        d += 1
    if n > 1: fac[n] = 1
    return fac


def main():
    assert (407791**6-117649**6-290142**6) == 42**6*N
    assert LABELS == (1**6+7**6,11**6+19**6)
    assert gcd(1,7) == gcd(11,19) == 1
    # Distinct GLOBAL classes, witnessed already by their local classes at 31.
    expected = {31: {(0,1,1)}, 79: {(0,0,1)}}
    records = []
    for p in PRIMES:
        roots, classes, points, triples = local_table(N,p)
        assert all(0 not in t for t in triples)
        allowed = allowed_assignments(N,LABELS,p)
        assert allowed == expected[p]
        vals = (4,3,8,4,2,4) if p == 31 else (3,9,8,3,22,12)
        ids = next(iter(allowed))
        minor = witness(N,LABELS,ids,p,vals)
        records.append(dict(p=p, residual_mod_p=N%p, residual_class=classes[N%p],
                            label_classes=[classes[m%p] for m in LABELS],
                            complete_triple_table=sorted(triples), allowed=sorted(allowed),
                            smooth_witness=vals, jacobian_minor=minor))
    assert not set.intersection(*(expected[p] for p in PRIMES))
    # Stronger than testing all pairs of labels at one prime: at 67, (1,1,1)
    # is absent although all two-edge projections (1,1) occur.
    _, _, _, triples67 = local_table(N,67)
    projected = {tuple(sorted(t)) for triple in triples67 for t in combinations(triple,2)}
    assert (1,1) in projected and (1,1,1) not in triples67
    # True triples, repeats included, must pass every applicable local filter.
    controls = 0
    for bases in combinations_with_replacement(range(1,11),3):
        a,b,c = bases
        n = a**6+b**6+c**6
        labels = (a**6+b**6,a**6+c**6,b**6+c**6)
        for p in (31,67,79):
            assert (0,1,2) in allowed_assignments(n,labels,p)
            controls += 1
        edges = {(0,1):trial_factors(labels[0]),(0,2):trial_factors(labels[1]),
                 (1,2):trial_factors(labels[2])}
        assert non6_graph_bipartite(edges,3)
    assert not non6_graph_bipartite({(0,1):{13:1},(0,2):{13:3},(1,2):{13:5}},3)
    # Even exponents not divisible by six are also forbidden on an odd cycle.
    assert not non6_graph_bipartite({(0,1):{13:2},(0,2):{13:4},(1,2):{13:2}},3)
    result = dict(status='conditional two-label family excluded, not the original problem',
                  N=N, labels=LABELS, local_certificates=records,
                  joint_assignments=[], local_positive_controls=controls,
                  true_triangle_graph_controls=220,
                  pairwise_projection_is_insufficient=True)
    path = Path(__file__).with_name('joint-result.json')
    path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
