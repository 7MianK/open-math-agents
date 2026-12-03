"""Configure exact group searches on catalogue twists and explicit cube sums."""
import itertools,json,math
from fractions import Fraction as F
from pathlib import Path
from catalogue import twist,encode

ROOT=Path(__file__).parent

def point(d,a,b):
    assert a**3+b**3==d
    u,v=12*d/(a+b),36*d*(a-b)/(a+b)
    assert v*v==u**3-432*d*d
    return encode((u,v))

def scales(s,bound):
    return [[v.numerator,v.denominator] for v in sorted({s*F(i,j) for i in range(1,bound+1) for j in range(1,bound+1)})]

def build():
    jobs=[]
    catalogue=json.loads((ROOT/'catalogue.json').read_text())['curves']
    low={}
    for m,n in itertools.product(range(1,51),repeat=2):
        if math.gcd(m,n)!=1:continue
        d,s=twist(F(m,n));low.setdefault(d,set()).add(s)
    for c in catalogue:
        d=c['d']; r=c['rank']
        ss={F(*s) for s in scales(F(1),7)}|low.get(d,set())
        jobs.append(dict(tag='catalogue',name=c['label'],d=d,rank=r,box=[80 if r==1 else 22]*r,
                         tors=c['tors'],points=c['points'],scales=[[s.numerator,s.denominator] for s in sorted(ss)]))
    for b in range(1,51):
        for a in range(1,b+1):
            if math.gcd(a,b)!=1:continue
            d,s=twist(F(a**3+b**3))
            P=point(d,a/s,b/s)
            jobs.append(dict(tag='cube_sums',name=f'{a}+{b}',d=d,rank=1,box=[13],tors=[],points=[P],scales=scales(s,3)))
    for ps in [[(1,12),(9,10)],[(2,16),(9,15)],[(167,436),(228,423),(255,414)],
               [(2421,19083),(5436,18948),(10200,18072),(13322,16630)]]:
        total=ps[0][0]**3+ps[0][1]**3
        assert all(a**3+b**3==total for a,b in ps)
        d,s=twist(F(total))
        rank=len(ps)
        jobs.append(dict(tag='multiple_representations',name=str(total),d=d,rank=rank,
                         box=[{2:18,3:6,4:3}[rank]]*rank,tors=[],
                         points=[point(d,a/s,b/s) for a,b in ps],scales=scales(s,5)))
    return jobs

if __name__=='__main__':
    print(json.dumps(build(),separators=(',',':')))
