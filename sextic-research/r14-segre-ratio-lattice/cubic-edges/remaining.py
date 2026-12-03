"""Certify extra inert-prime obstructions on the actual positive rational endpoints."""
from pathlib import Path
from fractions import Fraction as Q
from math import gcd,lcm
from sympy import primerange
import json,sys
ROOT=Path(__file__).resolve().parent
sys.set_int_max_str_digits(0)
def first(r):
    n,d=r.as_integer_ratio()
    for p in primerange(3,100001):
        if p%4!=3:continue
        v=0
        while n%p==0:n//=p;v+=1
        while d%p==0:d//=p;v-=1
        if v%6:return p,v
    for v,t in [(n,1),(d,-1)]:
        while v%2==0:v//=2
        if v%4==3:return 'odd-cofactor-mod4',t
    return None
def ob(s):
    F,E=(Q(n,d) for n,d in s['F']);n,d=s['alpha'];r=Q(n,d)
    ans=first(r)
    if ans:return ans
    # Factor n^3-m^3 into two factors with gcd dividing 3 for coprime n,m.
    f,e=(F/E).as_integer_ratio(); h=f-e;z=f*f+f*e+e*e
    for p in [2,3]:
        while h%p==0:h//=p
        while z%p==0:z//=p
    for i,v in enumerate([h,z]):
        # Remove all primes in the rational scale from a partial factor; the
        # remaining cofactor has exponent in only one numerator factor.
        aa=gcd(v,r.denominator); scale=lcm(F.denominator,E.denominator)*gcd(F.numerator,E.numerator)
        aa=gcd(v,scale)
        while aa>1:v//=aa;aa=gcd(v,scale)
        if v%4==3:return ['coprime cofactor',i]
    return None
def run():
    rows=json.loads((ROOT/'construct.json').read_text());s=[]
    for v in rows:
        for z in v['lifts']:s.append([v['row'],z['i'],z['j'],ob(z)])
    (ROOT/'remaining.json').write_text(json.dumps(s,separators=(',',':'))+'\n')
    print('actual positive endpoints',len(s),'undecided',[z for z in s if z[-1] is None])
if __name__=='__main__':run()
