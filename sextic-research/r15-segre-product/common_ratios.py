"""Synchronize the two Gaussian/Eisenstein representatives at each tested place."""
from functools import cache
import json
from pathlib import Path
import sys
from sympy import primerange
from free_second import ROOT, descent, split, joint


@cache
def units(p,e):
    q=p**e
    sixth={pow(x,6,q) for x in range(q) if x%p}
    tags={}
    for x in range(1,q):
        if x%p and x not in tags:
            for t in sixth:tags[(x*t)%q]=x
    return tags


def key(x,y,p,e):
    q=p**e;cls=units(p,e)
    if x%p:return (0,y*pow(x,-1,q)%q,cls[x%q])
    if y%p:return (1,x*pow(y,-1,q)%q,cls[y%q])
    return None


@cache
def possible(p,e,a,b,target,gaussian):
    q=p**e
    ts={target*t%q for t in joint.powers(p,e,6)}
    squares=joint.powers(p,e,2);out=set()
    for h,k in joint.directions(p,e,gaussian):
        x=(a*h-b*k)%q
        y=(a*k+b*h-(0 if gaussian else b*k))%q
        if x%p==y%p==0:continue
        if gaussian:
            if (x**4-x*x*y*y+y**4)%q not in ts:continue
            x=x*x%q;y=y*y%q
            out.add(key(y,x,p,e))
        elif x not in squares or y not in squares or (x+y)%q not in ts:continue
        out.add(key(x,y,p,e))
    return out


def representatives(A,B,fac):
    gg=[z for z in descent.allocations([(p,e) for p,e in fac if A%p==0]) if joint.test(z,B,True) is None]
    ee=[z for z in joint.ereps([(p,e) for p,e in fac if B%p==0]) if joint.test(z,A,False) is None]
    return gg,ee


def sweep(A,B,fac,bound=400):
    gs,es=representatives(A,B,fac);alive=[(g,e) for g in gs for e in es]
    counts=[len(alive)];trace=[]
    tests=[(2,4),(3,3)]+[(int(p),1) for p in primerange(5,bound+1)]+[(2,8),(3,5),(7,3),(13,2),(19,2),(31,2)]
    for p,k in tests:
        q=p**k
        prev=len(alive)
        alive=[(g,e) for g,e in alive if not possible(p,k,g[0]%q,g[1]%q,B%q,True).isdisjoint(possible(p,k,e[0]%q,e[1]%q,A%q,False))]
        if len(alive)<prev:trace.append((p,k,len(alive)))
        if not alive:break
    return len(gs),len(es),trace,alive


def run(path):
    for line in Path(path).read_text().splitlines():
        d=json.loads(line)
        for A,B in d['branches']:
            g,e,trace,live=sweep(A,B,d['factors'])
            print(json.dumps({'u':d['u'],'v':d['v'],'A':A,'B':B,'start':[g,e],'trace':trace,'live':live}),flush=True)


def controls():
    from free_second import factors
    for u,v in [(9,13),(44,117),(1,2),(3,5)]:
        fs=factors(u**6+v**6);fac=[(p,e%6) for p,e in fs.items() if e%6]
        found=False
        for A,B in split.allocations(fac):
            if split.tryrow(A,B,fac,False) is None and sweep(A,B,fac,100)[-1]:found=True;break
        assert found,(u,v)
    print('four distinct positive pairs survived synchronized class and ratio tests',flush=True)


if __name__=='__main__':
    controls()
    for path in sys.argv[1:]:run(path)
