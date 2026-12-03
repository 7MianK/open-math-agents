"""The cubic gap is independently scalable: (Z^3-W^3)/T may be any nonzero cube."""
from functools import cache
from pathlib import Path
import sys,json
from collections import Counter
from math import gcd
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from fibres import inputs,powers
from bad import val,is_power_class

@cache
def values(p,k,c,d):
    m=p**k
    sixth=powers(m,6)
    unit={pow(i,6,m) for i in range(1,m) if i%p}
    return {(c*x+d*y)%m for x in sixth for y in unit}|{(c*x+d*y)%m for x in unit for y in sixth}

@cache
def low(p,k,t,cs):
    # For w mod p^k filter using the gap cube condition, which may have a denominator.
    m=p**k
    return {((1-pow(w,6,m))%m) for w in range(m)
            if is_power_class((1-w**3)%m,t,p,k,3)}

def check(row,p,k):
    _,_,_,_,_,ca,da,c,d,t=row;m=p**k
    c//=p**(6*val(gcd(*ca),p))
    d//=p**(6*val(gcd(*da),p))
    A=values(p,k,c%m,d%m)
    # Away from the exceptional singleton, or its opposite cube root.
    # 1-w^3 is near 2 or the other factor 1+w^3 is near 2.
    ct=val(t,p)
    if is_power_class(2,t,p,val(2,p)+2*val(3,p)+1,3):return False
    if any(is_power_class(a,2*t,p,k,3) for a in A):return False
    # m=0: one of the normalized pair scales is a p-adic unit.
    return A.isdisjoint(low(p,k,t,0))
def run():
    cert=[];free=[];h=Counter()
    for r in inputs():
        for p,k in ((2,5),(3,4),(7,2)):
            if check(r,p,k):cert.append([*r[:5],p,k]);h[p]+=1;break
        else:free.append(r[:5])
    print('arbitrary rational cubic-gap scale',len(cert),'excluded',len(free),'open',h,flush=True)
    (ROOT/'whole-excluded.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    (ROOT/'whole-open.json').write_text(json.dumps(free,separators=(',',':'))+'\n')
if __name__=='__main__':run()
