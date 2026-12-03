from fractions import Fraction as Q
from pathlib import Path
import json,sys
sys.set_int_max_str_digits(0)
r=json.loads((Path(__file__).resolve().parent/'construct.json').read_text())
for ab,ij in [((1,6),(12,18)),((8,11),(0,14))]:
    v=next(v for v in r if tuple(v['row'][1:3])==ab)
    l=next(g for g in v['lifts'] if (g['i'],g['j'])==ij)
    F,E=(Q(n,d) for n,d in l['F']);a,b=ab
    assert F>E>0 and F**3+E**3==a**6+b**6
    for p,m in [(2,8),(3,9),(7,7)]:
        n,d=((F**3-E**3)/2).as_integer_ratio();e=0
        while n%p==0:n//=p;e+=1
        while d%p==0:d//=p;e-=1
        assert e%6==0 and n*pow(d,-1,m)%m==1
    print(ab,ij,'positive and twice local sixth powers at 2,3,7')
