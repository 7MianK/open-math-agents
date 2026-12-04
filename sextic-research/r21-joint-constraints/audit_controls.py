"""Independent exact checks of numerical examples in coverage-audit.md."""
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
from joint_check import N, local_table, prime


def valuation(n,p):
    assert n
    e=0
    while n%p == 0:
        n//=p; e+=1
    return e


def main():
    p=313; q=p*p
    a,b,c=1,75095,53439
    pairs=((a**6+b**6)%q,(a**6+c**6)%q,(b**6+c**6)%q)
    assert pairs == (313,84350,84661)
    assert (a**6+b**6+c**6-N)%q == 0
    assert (6*b**5)%p and (6*c**5)%p
    assert 15689%p and 117713%p
    bases=(1,6,14557,14562)
    vals=tuple(valuation(a**6+b**6,5) for a,b in combinations(bases,2))
    assert vals == (0,6,1,1,1,0)
    ps=(13,37,61); qs=(132,1303,2583)
    for p,r in zip(ps,qs): assert pow(r,6,p*p) == p-1
    xs=(1,813465277,448369338,400940333,789577596,742148591,377052652,329623647)
    for i,x in enumerate(xs):
        for j,(p,r) in enumerate(zip(ps,qs)):
            assert x%(p*p) == (r if (i>>(2-j))&1 else 1)
    for i,j in combinations(range(8),2):
        for k,p in enumerate(ps):
            e=valuation(xs[i]**6+xs[j]**6,p)
            assert e == int(bool(((i^j)>>(2-k))&1))
    exceptional=[]
    for p in range(5,401):
        if not prime(p): continue
        h={pow(x,6,p) for x in range(p)}
        if not any((-1-x)%p in h for x in h): exceptional.append(p)
    assert exceptional == [7,31,67,79,139,223]
    witnesses={7:(0,0,6),31:(28,27,23),67:(0,50,50),79:(0,74,68),139:(0,138,125),223:(0,0,158)}
    for p,point in witnesses.items():
        assert (sum(x**6 for x in point)-N)%p == 0
        assert any((6*x**5)%p for x in point)
    assert N%8 == N%9 == 3
    projection_counts=[]
    for n,p,expected in [(N,67,(5,14)),(10592785381324237969341907,79,(7,16))]:
        _,_,_,triples=local_table(n,p)
        pairs={tuple(sorted(t)) for triple in triples for t in combinations(triple,2)}
        labels=sorted({t for triple in triples for t in triple})
        closure={t for t in combinations_with_replacement(labels,3)
                 if all(pair in pairs for pair in combinations(t,2))}
        assert (len(triples),len(closure)) == expected
        projection_counts.append(dict(p=p,N=n,true_triples=len(triples),pairwise_closure=len(closure)))
    result=dict(new_prime=313,new_prime_pair_residues=[313,84350,84661],
                p4_valuations=vals,crt_vertices=8,crt_prime_pair_checks=84,
                exceptional_primes_through_400=exceptional,projection_counts=projection_counts)
    Path(__file__).with_name('audit-controls-result.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
