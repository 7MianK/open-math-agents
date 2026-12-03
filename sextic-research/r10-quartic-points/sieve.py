"""Intersections of the eight global 2-Selmer classes across finite good primes."""
import json,itertools,sys,math
from pathlib import Path
from sympy import primerange
ROOT=Path(__file__).parent
aa=7;bb=8;d=541977;A=9*d*aa**2;B=6*d*aa**4;C=A*d*(aa**6+32*bb**6)
rows=[json.loads(x) for x in (ROOT.parent/'ternary-brauer-r8'/'factors.jsonl').read_text().splitlines()]
maps=[json.loads(x) for x in (ROOT/'maps.jsonl').read_text().splitlines()]
def ev(v,n,p):
    z=0
    for c in reversed(v):z=(z*n+c)%p
    return z
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    m=((3*x*x+2*B*x+C)*pow(2*y,-1,p) if x==u else (y-v)*pow(x-u,-1,p))%p
    s=(m*m-B-x-u)%p
    return s,(m*(x-s)-y)%p
def group(p):
    roots={i*i%p:i for i in range(p)}
    E={None}|{(i,y) for i in range(p) for v in [roots.get(i*(i*i+B*i+C)%p)] if v is not None for y in [v,(-v)%p]}
    H={add(t,t,p) for t in E};reps=[];covers=[]
    for q,xn,yn in maps:
        chosen=None
        for u in range(p):
            t=roots.get(ev(q,u,p))
            if not t:continue
            rep=ev(xn,u,p)*pow(t,-2,p)%p,ev(yn,u,p)*pow(t,-3,p)%p
            assert rep in E,(p,u,rep)
            chosen=(u,t);break
        if chosen is None:return
        covers.append(chosen);reps.append(rep)
    cs=[]
    for i in range(8):
        q=None
        for j in range(3):
            if i&(1<<j):q=add(q,reps[j],p)
        cs.append({add(q,h,p) for h in H})
    return E,roots,H,covers,reps,cs
def compatible(n,p,E,roots):
    den=32*n;units6={pow(x,6,p) for x in range(p)}
    out=set()
    if den%p and pow(den,-1,p) in units6:out.add(None)
    for T in E-{None}:
        x,y=T;u=x*pow(A,-1,p)%p
        if u not in roots:continue
        f=(u**3+15*aa**2*u**2+15*aa**4*u+aa**6+32*bb**6)%p
        if (not den%p and f==0) or (den%p and f*pow(den,-1,p)%p in units6):out.add(T)
    return out
def test(limit=1500):
    alive={i:set(range(8)) for i in (3,)};stages={i:[] for i in alive}
    for p in primerange(5,limit+1):
        if (A*C*(B*B-4*C))%p==0:continue
        gg=group(p)
        if not gg:continue
        E,roots,H,w,reps,cs=gg
        for i in alive:
            if not alive[i]:continue
            n,fs,es=rows[i]
            if n%p==0 and es[fs.index(p)]%6==0:continue
            ok=compatible(n,p,E,roots)
            keep={j for j,v in enumerate(cs) if ok&v}
            if (new:=alive[i]&keep)!=alive[i]:
                stages[i].append(dict(p=p,order=len(E),doubles=len(H),cover_lifts=w,representatives=reps,compatible=len(ok),classes=sorted(keep),joint=sorted(new)))
            alive[i]=new
        if all(not x for x in alive.values()):break
    return dict(alive={i:sorted(s) for i,s in alive.items()},stages=stages)
if __name__=='__main__':
    v=test(int(sys.argv[1]) if len(sys.argv)>1 else 1500)
    (ROOT/'sieve.json').write_text(json.dumps(v,indent=2)+'\n')
    print(json.dumps(v,separators=(',',':')))
