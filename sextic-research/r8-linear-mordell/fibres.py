"""Mordell quotients of each sixth-power allocation of the linear quartic."""
from fractions import Fraction
from pathlib import Path
from functools import cache
from math import prod
from itertools import chain
import json
from sympy import factorint

ROOT=Path(__file__).resolve().parent
@cache
def reduce_six(a):
    f=factorint(a.numerator)
    for p,k in factorint(a.denominator).items():
        f[p]=f.get(p,0)-k
    z=Fraction(prod(Fraction(int(p))**(int(k)//6) for p,k in f.items()))
    reduced=a/z**6
    assert reduced.denominator==1
    return reduced.numerator,z

def quotients(a,b,c):
    d=Fraction(24*c,(a*b)**2)
    return [reduce_six(33*d*d), reduce_six(33**2*d)]

if __name__=='__main__':
    ref=ROOT.parent/'two-linear'
    data=json.loads((ref/'ratio-descent.json').read_text())
    curves=set()
    for case in data['cases']:
        for a,b,c,dead in case['assignments']:
            if not dead: curves.update(u[0] for u in quotients(a,b,c))
    print(len(curves))
    (ROOT/'models.txt').write_text('\n'.join(map(str,sorted(curves)))+'\n')
