"""Exact elliptic multiples, the ternary obstruction at 223, and the height transfer."""
import json
from fractions import Fraction as Q
from math import gcd,lcm
from pathlib import Path
ROOT=Path(__file__).resolve().parent
P=(Q(3),Q(36))

def add(a,b):
    if a is None: return b
    if b is None: return a
    x,y=a; u,v=b
    if x==u and y==-v: return None
    slope=(3*x*x+96*x+279)/(2*y) if x==u else (v-y)/(u-x)
    z=slope*slope-48-x-u
    return z,slope*(x-z)-y

def mul(n):
    q,p=None,P
    while n:
        if n%2: q=add(q,p)
        p=add(p,p);n//=2
    return q

def val(q,p):
    assert q
    def v(n):
        i=0
        while n%p==0:i+=1;n//=p
        return i
    return v(q.numerator)-v(q.denominator)

def group_check(p,k):
    # In a minimal integral equation, negative x-valuation characterizes E_1.
    assert all(val(mul(i)[0],p)>=0 for i in range(1,k))
    x,y=mul(k)
    assert val(x,p)<0
    return {'p':p,'order_mod_E1':k,'parameter_valuation':val(-x/y,p)}

def main():
    checks=[group_check(p,k) for p,k in [(3,12),(7,10),(223,54)]]
    assert [x['parameter_valuation'] for x in checks]==[1,2,1]
    res={pow(z,6,223) for z in range(223)}
    assert all((a+b+c)%223!=0 for a in res for b in res for c in res if a or b or c)
    m=324*223**5; z=24010
    period=lcm(m,z)
    # In the mixed branch n=1 (mod m) and n=-1 (mod z).
    g=gcd(m,z)
    lo=1+m*((-2//g)*pow(m//g,-1,z//g)%(z//g))
    q=min(lo,period-lo,period-1)
    assert (lo-1)%m==(lo+1)%z==0 and q==739009217916569951
    decimal_bound=(Q(465*q*q,256)-Q(17,3)-2)*Q(3,20)
    exponent=decimal_bound.numerator//decimal_bound.denominator
    assert exponent>10**35
    source=json.loads((ROOT.parent/'two-linear/ratio-descent.json').read_text())
    cells=[cell for row in source['cases'] for cell in row['assignments'] if cell[-1]==0]
    assert len(source['cases'])==172 and len(cells)==190
    assert sum(c==6 for a,b,c,dead in cells)==189
    assert [(a,b,c) for a,b,c,dead in cells if c!=6]==[(1766,11421,3552)]
    assert (6*11421**4*pow(3552,-1,883))%883==167 and pow(167,147,883)==546
    print(json.dumps(dict(group_checks=checks,nonzero_ternary_zeroes_mod223=0,
                          modulus_with_223=m,other_modulus=z,period=period,minimum_multiplier=q,
                          log10F_strictly_above=exponent,shape_count=172,quartic_sixth_cases=189,
                          remaining_coefficient_exclusion=883),indent=2))

if __name__=='__main__':main()
