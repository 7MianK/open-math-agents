"""All-denominator Kummer tests, including primes dividing the cubic gap."""
from collections import Counter
from functools import cache
from math import gcd
import json
from sympy import factorint
from fibres import ROOT, powers, primes

def val(x,p):
    if not x: return 10**6
    v=0
    while not x%p:
        v+=1
        x//=p
    return v

@cache
def units(p, k, e):
    m=p**k
    return {pow(x,e,m) for x in range(m) if x%p}

def is_power_class(x,a,p,k,e):
    """Possible x/a being an e-th power given only x modulo p^k."""
    v=val(x,p)
    if v>=k: return True
    n=val(a,p)
    if (v-n)%e: return False
    # At p=2,3 reduce to a constant-depth sufficient unit-power test.
    depth=min(k-v,2*val(e,p)+1)
    m=p**depth
    return (x//(p**v)*pow(a//(p**n),-1,m))%m in units(p,depth,e)

@cache
def cubes_nonzero(p,k):
    m=p**k
    return {pow(x,3,m) for x in range(1,m) if x%p}

def bad_prime(c,d,t,p,k):
    const=t*t-c
    n,dv=val(2*t,p),val(d,p)
    depth=2*val(3,p)+1
    # Existence of unrestricted poles when 2T/D is a local cube.
    if (n-dv)%3==0 and is_power_class(2*t,d,p,n+depth,3):
        return False
    m=p**k
    for h in powers(m,3):
        if is_power_class(h+t,1,p,k,3) and is_power_class(2*t*h+const,d,p,k,6):
            return False
    kmax=max(0,(n-val(const,p)+2*val(6,p))//3)
    for j in range(1,kmax+1):
        shift=p**(3*j)
        for h in cubes_nonzero(p,k):
            if is_power_class(h+shift*t,1,p,k,3) and is_power_class(2*t*h+shift*const,shift*d,p,k,6):
                return False
    return True

def factor_obstruction(c,d,t):
    for p,v in factorint(abs(t)).items():
        if p%4==3 and d%p and v%3: return int(p)
    return None

def run():
    rows=json.loads((ROOT/'open.json').read_text())
    cert=[];left=[];hist=Counter()
    settings=[(2,9),(3,6),(5,3),(7,3),(11,2),(13,2),(17,2),(19,2),(29,2),(31,2)]
    for row in rows:
        i,side,e,f,sign,cc,dd,c,d,t=row
        w=factor_obstruction(c,d,t)
        if w:
            cert.append([i,side,e,f,sign,'gap',w]);hist['gap']+=1;continue
        for p,k in settings:
            if bad_prime(c,d,t,p,k):
                cert.append([i,side,e,f,sign,'valuation',p,k]);hist[p]+=1;break
        else:
            for p,k in ((2,15),(3,9),(7,5)):
                if bad_prime(c,d,t,p,k):
                    cert.append([i,side,e,f,sign,'valuation',p,k]);hist[p]+=1;break
            else: left.append(row)
    (ROOT/'bad-obstructions.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    (ROOT/'open-bad.json').write_text(json.dumps(left,separators=(',',':'))+'\n')
    print('additional',len(cert),'remaining',len(left),hist,flush=True)
if __name__=='__main__':run()
