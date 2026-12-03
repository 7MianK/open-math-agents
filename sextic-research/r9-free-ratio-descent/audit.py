"""Check the output tables, certification for empty class lists and planted element classes."""
from pathlib import Path
from math import prod,isqrt
from fractions import Fraction
from sympy import factorint
from descent_ratio import ROOT,sieve,gp
from ramified import ramified
from coeff import test as check_coeff
from wild3 import test as check_three
import json

def key(x):return x['F'],x['U'],x['V']
def mul(x,y,d):
    a,b=x;c,e=y
    return a*c-d*b*e,a*e+b*c
def rational_classes(A,B,z,k):
    c=A**6+B**6;n=c*k**6+z**6
    d=prod(p for p,a in factorint(c).items() if a%2)
    h=isqrt(c//d);assert h*h*d==c
    al=(z**3,k**3*h)
    reps=[]
    for f,g,t in ((1,0,1),(3,1,17),(-2,5,9),(9,3,27),(2,-6,11)):
        b=mul(mul(mul(al,(f,g),d),(f,g),d),(f,g),d)
        reps.append([int(b[0]),int(b[1]),t**3])
    row=dict(F=0,U=A,V=B,H=c,N=n,D=d,reps=reps)
    alive,stages=sieve(c,n,d,reps)
    alive,_=ramified(row,alive)
    alive,_=check_coeff(row,alive)
    alive=check_three(row,alive)
    assert alive==list(range(5)),(A,B,z,k,alive)

def main():
    table={key(r):r for r in [json.loads(p.read_text()) for p in ROOT.glob('case-*.json')]}
    assert len(table)==99
    empties=sorted({r['D'] for r in table.values() if not r['reps']})
    for d in empties:assert gp(f'K=bnfinit(x^2+{d});print(bnfcertify(K));')==[1]
    end={key(r):r for r in map(json.loads,(ROOT/'wild3.jsonl').read_text().splitlines())}
    logs=[{key(r):r for r in map(json.loads,(ROOT/f).read_text().splitlines())} for f in ('ramified.jsonl','coeff.jsonl')]
    for k,row in table.items():
        a,st=sieve(row['H'],row['N'],row['D'],row['reps'])
        assert a==row['survivors'] and st==row['stages']
        a,st=ramified(row,a);assert a==logs[0][k]['survivors'] and st==logs[0][k]['stages']
        a,st=check_coeff(row,a);assert a==logs[1][k]['survivors'] and st==logs[1][k]['stages']
        assert check_three(row,a)==end[k]['survivors']
    for args in [(1,1,1,1),(1,2,1,3),(1,3,4,1),(2,3,3,2),(3,4,2,5),
                 (4,5,3,7),(2,7,11,3),(5,6,8,1),(7,9,3,11),(5,44,117,1)]:
        rational_classes(*args)
    # The planted nonintegral triple (5,44,117)/5 has an element literally present in the table.
    x=table[0,5,44];idx=x['reps'].index([117**3,1,1]);assert idx in end[0,5,44]['survivors']
    src=ROOT.parent/'sextic-fibres-r8'
    stats={}
    for group in ('first','all'):
        rows=json.loads((src/f'ratios-{group}.json').read_text())['survivors']
        ks=[(r[0],r[2],r[3]) for r in rows]
        stages=[sum(not table[k]['reps'] for k in ks),sum(not table[k]['survivors'] for k in ks)]
        stages.extend(sum(not data[k]['survivors'] for k in ks) for data in (*logs,end))
        stats[group]=dict(total=len(rows),excluded=stages)
    out=dict(cases=99,stages=['global classes','good reductions','primes of N','ramified primes of H','3-adic'],cohorts=stats,
             extra_field_certificates=empties,planted_element_checks=50,exact_planted_class=idx)
    (ROOT/'audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
