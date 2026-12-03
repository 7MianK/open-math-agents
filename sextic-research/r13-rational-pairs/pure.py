"""Complete the unbounded-denominator pure cyclotomic-factor cases."""
import json
from functools import cache
from math import isqrt,gcd
from pathlib import Path
from sympy import primerange
from pairs import roots,lattice
HERE=Path(__file__).resolve().parent
H=4000
CAP=isqrt(H**4//13)
ps=[int(p) for p in primerange(13,CAP+1) if p%12==1]
@cache
def quartic(p,e):
    m,rs=roots(p,e)
    good=[r for r in rs if (r**4-r*r+1)%m==0]
    assert len(good)==4
    return m,good

def visit(k=0,d=1,f=()):
    if d>100000:yield d,f
    for i in range(k,len(ps)):
        p=ps[i];z=d*p;e=1
        if z>CAP:break
        while z<=CAP:
            yield from visit(i+1,z,(*f,(p,e)));z*=p;e+=1

def main():
    den=lines=0;hits=[]
    for d,f in visit():
        den+=1;m=1;rs=[0]
        for p,e in f:
            t,loc=quartic(p,e);iv=pow(m,-1,t)
            rs=[r+m*((s-r)*iv%t) for r in rs for s in loc];m*=t
        assert m==d**6
        for r in rs:
            lines+=1
            for u,v in lattice(m,r,H*d):
                if gcd(v,d)!=1:continue
                assert (u**4-u**2*v**2+v**4)%m==0
                n=(u**6+v**6)//m;hits.append([n,u,v,d])
    rec=dict(height=H,pure_quartic_cap=CAP,denominators_above_100000=den,lattices=lines,hits=hits)
    (HERE/'pure.json').write_text(json.dumps(rec,separators=(',',':'))+'\n')
    print(rec)
if __name__=='__main__':main()
