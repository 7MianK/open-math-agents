"""Verify only the unconditional public subset by finite arithmetic. --recompute redoes PARI."""
import argparse
import json
import subprocess
from math import gcd
from pathlib import Path

from sympy import isprime
from sieve import ROOT, GP, check_polynomials, generate, models
from verify import finite
from audit_local import verify as verify_local


def verify(recompute=False):
    data=json.loads((ROOT/'publish-data.json').read_text())
    ns=[json.loads(line)[0] for line in (ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
    verify_local()
    verify_local('family-local-3-2.json')
    cleared=set()
    for row in data['rows']:
        a,b,n,d,i=(row[k] for k in ('a','b','N','d','seed_index'))
        if i is not None:assert ns[i]==n
        for cv,m in zip(row['curves'],models(a,b,n),strict=True):
            assert cv['model']==m and all(ok==1 for _,ok in cv['fields'])
            check_polynomials(m,cv['covers'])
            if recompute:
                recalculated=generate(m,True,timeout=None)
                assert recalculated['covers']==cv['covers'] and recalculated['fields']==cv['fields']
        labels={(x,y) for x in range(1<<len(row['curves'][0]['covers']))
                      for y in range(1<<len(row['curves'][1]['covers']))}
        for place in row['used']:
            assert isprime(place['p']) and place['p']>2
            for cv in row['curves']:
                u,v,w=cv['model']
                assert (u*u*v*v-4*v**3-4*u**3*w-27*w*w+18*u*v*w)%place['p']
            check=finite(row,place)
            labels.intersection_update(map(tuple,check['allowed']))
            assert sorted(labels)==list(map(tuple,place['remaining']))
        assert sorted(labels)==list(map(tuple,row['remaining']))
        if i is None:
            assert (a,b,n)==(7,8,2**6+5**6+8**6) and labels=={(3,1)}
        elif (a,b,i)==(3,2,336):
            rankzero=data['rankzero']
            model=rankzero['curve']; assert model==[0,row['curves'][1]['model'][0],0,*row['curves'][1]['model'][1:]]
            rr=rankzero['outputs'];assert rr==[[[1525932,1]],[0,0,2,[]],[1,[],[]]]
            _,u,_,v,w=model;orders=[]
            for p,card in rankzero['good_prime_counts']:
                assert isprime(p) and (u*u*v*v-4*v**3-4*u**3*w-27*w*w+18*u*v*w)%p
                assert 1+sum((y*y-((x+u)*x*x+v*x+w))%p==0 for x in range(p) for y in range(p))==card
                orders.append(card)
            assert gcd(*orders)==1 and n%13==0 and n%169 and (a**6+32*b**6)%13
            if recompute:
                gp=f'E=ellinit({model});T=ellrankinit(E);print(vector(#T[3],i,[T[3][i].disc,bnfcertify(T[3][i])]));print(ellrank(T));print(elltors(E));\n'
                g=subprocess.run([GP,'-fq','-s','192M'],input=gp,text=True,capture_output=True)
                assert not g.stderr and list(map(json.loads,g.stdout.splitlines()))==rr
            cleared.add((a,b,i))
        else:
            assert not labels
            if d is None:cleared.add((a,b,i))
    all3=set(json.loads((ROOT/'family-local-3-2.json').read_text())['survivors'])
    assert all((3,2,i) in cleared for i in all3)
    assert all((7,8,i) in cleared for i in (39,48,113))
    print('3/2: all 437 fixed-sum sextics excluded. 7/8: 436 excluded here without a fixed d.')
    print('Every archived unrestricted exclusion has full cubic-class/unit certification.')
    return cleared


if __name__=='__main__':
    opt=argparse.ArgumentParser()
    opt.add_argument('--recompute',action='store_true',help='also regenerate PARI 2-covers and certify the cubic fields')
    verify(opt.parse_args().recompute)
