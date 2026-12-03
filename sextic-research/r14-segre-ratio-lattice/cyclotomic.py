"""Synchronize all four cyclotomic factors of a primitive sixth-power endpoint difference."""
from build import ROOT,prod
from math import gcd
from itertools import product
from functools import cache
from sympy import primerange
from collections import Counter
import json
def split3(coef,fs):
    parts=[(coef,1)]
    for p,e in fs.items():
        if p<=3 or p%3!=1 or coef%p:continue
        t=p**e
        parts.extend((a//t,b*t) for a,b in parts[:])
    return parts
def allocate(u,v,fs):
    for minus,plus in [(u,v),(v,u)]:
        for (A,C),(B,D) in product(split3(minus,fs),split3(plus,fs)):
            t=h=0
            while A%3==0:t+=1;A//=3
            while B%3==0:h+=1;B//=3
            if not t and not h:yield A,B,C,D
            if not h:yield A*3**((t-1)%6),B,C*3,D
            if not t:yield A,B*3**((h-1)%6),C,D*3
def polys(x,y):return x-y,x+y,x*x+x*y+y*y,x*x-x*y+y*y
@cache
def charts(p,m):
    unit={pow(x,6,m) for x in range(m) if x%p}
    tags={};representatives={}
    for z in range(m):
        if z not in tags:
            i=len(representatives);representatives[i]=z
            for v in unit:tags[z*v%m]=i
    # Normalize one of the two primitive endpoint coordinates to a representative
    # modulo unit sixth powers; this preserves all four individual sixth-power classes.
    pts={(d*r%m,d) for d in representatives.values() if d%p for r in range(m)}
    pts.update((d,d*r%m) for d in representatives.values() if d%p for r in range(0,m,p))
    signatures={tuple(tags[v%m] for v in polys(x,y)) for x,y in pts}
    pow6={pow(i,6,m) for i in range(m)}
    images={i:{tags[v*x%m] for x in pow6} for i,v in representatives.items()}
    return tags,signatures,images
@cache
def permitted(p,m,codes):
    tags,sig,im=charts(p,m)
    return any(tuple(v) in sig for v in product(*(im[t] for t in codes)))
def witness(row):
    for p,m in [(7,7),(13,13),(19,19),(31,31),(37,37),(43,43),(61,61),(2,64),(3,81),(7,49),(13,169),(19,361),(3,243),(2,256),(3,729)]+[(int(p),int(p)) for p in primerange(67,302) if p%6==1]:
        tags,sig,im=charts(p,m)
        if not permitted(p,m,tuple(tags[v%m] for v in row)):return p,m
    return None
def controls():
    from build import factors
    for f,e in [(3,1),(101,65),(18481,289),(1000,37),(4852,4851)]:
        a,b,c,d=polys(f,e);fs=factors([a,b,c,d,f**3-e**3,f**3+e**3,f**6-e**6])
        sf=lambda v:prod(p**(e%6) for p,e in fs[v].items())
        actual=tuple(map(sf,[a,b,c,d]));s1,s2=sf(f**3-e**3),sf(f**3+e**3)
        fac={p:v%6 for p,v in fs[f**6-e**6].items() if v%6}
        assert actual in set(allocate(s1,s2,fac)) and witness(actual) is None
def run():
    controls()
    rows=json.loads((ROOT/'endpoint-search.json').read_text())['records']
    ix=json.loads((ROOT/'inverse-models.json').read_text())['live'];ff={(i,j):dict(f) for i,j,k,f,ls in ix}
    res=[];n=0;count=Counter()
    for i,j,k,ls,*_ in rows:
        cands=set(s for a,b in ls for s in allocate(a,b,ff[(i,j)]));n+=len(cands)
        tests=[(s,witness(s)) for s in sorted(cands)];live=[s for s,v in tests if v is None]
        count['live' if live else 'out']+=1
        res.append([i,j,len(cands),live,tests])
    (ROOT/'cyclotomic-results.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
    print('candidates',n,'families',count,'surviving rows',[(i,j,len(l)) for i,j,n,l,t in res if l])
if __name__=='__main__':run()
