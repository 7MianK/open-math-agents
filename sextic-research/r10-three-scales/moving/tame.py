"""Direct local obstructions to the whole independently scaled cube-gap surface."""
import json
from collections import Counter
from functools import lru_cache
from math import gcd
from whole import ROOT,inputs,val,values
from fibres import primes,powers
from bad import factor_obstruction
from sympy import factorint
def tame(row,p):
    *_,cc,dd,c,d,t=row
    g=min(val(n,p) for n in cc)
    c=c//p**(6*g)%p
    g=min(val(n,p) for n in dd)
    d=d//p**(6*g)%p
    assert c and d
    six=powers(p,6);cube=powers(p,3)
    if -d*pow(c,-1,p)%p in six:return False
    v=val(t,p)
    if v%3: return True   # normalize min(v(z),v(w))=0, forcing v(z^3-w^3)>0, impossible valuation
    t=t//p**v%p
    # w^3=-z^3, or w^3=z^3.
    if 2*pow(t,-1,p)%p in cube:return False
    A=values(p,1,c,d)
    if any(2*t*h%p in A for h in cube if h):return False
    # z is a unit, so set z=1. The other projective chart has z=0,w=1.
    ok=any((1-w)%p and (1+w)%p and (1-w)*pow(t,-1,p)%p in cube and (1-w*w)%p in A for w in cube)
    if ok:return False
    return not ((-1)%p in A and (-pow(t,-1,p))%p in cube)
def run():
    seen={tuple(r[:5]) for r in json.loads((ROOT/'whole-excluded.json').read_text())}
    gap=[];good=[];remain=[]
    for row in inputs():
        if tuple(row[:5]) in seen:continue
        p=factor_obstruction(*row[-3:])
        if p:gap.append([*row[:5],p]);continue
        # Include ramified gap primes, even when they divided the unnormalized D.
        qset=sorted(set([p for p in primes(397) if p%12==7])|{int(p) for p in factorint(abs(row[-1])) if p%4==3 and val(row[-1],int(p))%3})
        for q in qset:
            # generic multiplicative lookup for large ramified primes: no enumeration
            if q>397:
                *_,cc,dd,c,d,t=row
                c=c//q**(6*min(val(n,q) for n in cc))%q
                d=d//q**(6*min(val(n,q) for n in dd))%q
                if q>3 and pow(-d*pow(c,-1,q)%q,(q-1)//gcd(6,q-1),q)!=1:
                    good.append([*row[:5],q]);break
            elif q>3 and tame(row,q):good.append([*row[:5],q]);break
        else:remain.append(row[:5])
    for tag, data in [('gap',gap),('tame',good),('remaining',remain)]:
        (ROOT/f'whole-{tag}.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('all freely scaled cubic gaps',len(seen),len(gap),len(good),len(remain),Counter(r[-1] for r in good),flush=True)
if __name__=='__main__':run()
