"""Replay the finite sieve and independently check all rational norm cube classes."""
from fractions import Fraction
from pathlib import Path
import json
from sympy import integer_nthroot
from sieve import HERE,N,sieve

def run():
    rows=[json.loads(q) for q in (HERE/'sieve.jsonl').read_text().splitlines()]
    expected={tuple(map(int,p.stem.split('-')[1:])) for p in (HERE.parent/'r9-slope-map').glob('everywhere-*-*.json')}
    assert len(rows)==len(expected)==20
    assert {(r['a'], r['b']) for r in rows}==expected
    total=0
    for r in rows:
        a,b=r['a'],r['b']
        z=json.loads((HERE/f'classes-{a}-{b}.json').read_text())
        d=z['d']; reps=z['alphas']
        for x,y,t in reps:
            q=Fraction(x*x+d*y*y,2*N*b*b*t*t)
            assert integer_nthroot(q.numerator,3)[1] and integer_nthroot(q.denominator,3)[1]
        total+=len(reps)
        assert sieve(a,b,d,reps)==r
        assert not r['survivors']
    assert total==770
    print('20 certified local fibres, 770 candidate ideal cube cosets; all eliminated.')
    print('All 770 norms equal 2*N*b^2 times a rational cube.')
    controls=[json.loads(s) for s in (HERE/'controls.jsonl').read_text().splitlines()]
    assert len(controls)==5 and all(r['matched'] and set(r['matched'])<=set(r['after_sieve']) for r in controls)
    print('5 planted controls preserve the exact nfroots-identified cube class.')

if __name__=='__main__':run()
