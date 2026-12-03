"""Iterate 2-Selmer restrictions Q=D+2^k S using verified rational representatives."""
from pathlib import Path
from math import gcd
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
import json,sys,subprocess
from sympy import primerange,sqrt_mod
from census import HERE,GP,seeds
def ev(coeffs,r,p):
    v=0
    for c in reversed(coeffs):v=(v*r+c)%p
    return v
def rootsof(f,p):
    cmd=f'print(Vec(lift(polrootsmod({f},{p}))));\n'
    o=subprocess.run([GP,'-fq'],input=cmd,capture_output=True,text=True,check=True);assert not o.stderr,o.stderr
    return json.loads(o.stdout)
def create(row,N,ps,p):
    d,a,b=row['row'][:3];A,B,C=(row[t] for t in 'ABC')
    if p<=3 or A*C*(B*B-4*C)%p==0:return
    E=None;six={pow(k,6,p) for k in range(p)} if p<300 else None
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P;u,v=Q
        if x==u and (y+v)%p==0:return None
        m=((3*x*x+2*B*x+C)*pow(2*y,-1,p) if x==u else (v-y)*pow(u-x,-1,p))%p
        z=(m*m-B-x-u)%p
        return z,(m*(x-z)-y)%p
    def neg(P):return None if P is None else (P[0],-P[1]%p)
    def mul(P,k):
        Q=None
        while k:
            if k%2:Q=add(Q,P)
            P=add(P,P);k//=2
        return Q
    def reduction(z):
        x,y=(F(*k) for k in z)
        if x.denominator%p==0:return None
        return tuple(v.numerator*pow(v.denominator,-1,p)%p for v in (x,y))
    def roots(z):
        s=sqrt_mod(z%p,p);return [] if s is None else sorted({int(s),-int(s)%p})
    rad=roots(B*B-4*C)
    torsroots=[0]+[(-B+e)*pow(2,-1,p)%p for e in rad]
    def cls(P):
        if P is None:return 0
        x=P[0];s=0
        for j,t in enumerate(torsroots):
            u=x-t if x!=t else 3*t*t+2*B*t+C
            if pow(u%p,(p-1)//2,p)==p-1:s|=1<<j
        return s
    base=[]
    for ff,xn,yn in row['maps']:
        for z in range(min(p,300)):
            ts=roots(ev(ff,z,p))
            if not ts or not ts[0]:continue
            t=ts[0];Q=ev(xn,z,p)*pow(t,-2,p)%p,ev(yn,z,p)*pow(t,-3,p)%p
            assert (Q[1]**2-Q[0]*(Q[0]**2+B*Q[0]+C))%p==0
            base.append(cls(Q));break
    if len(base)!=len(row['maps']):return
    gm=[0]
    for x in base:gm+=[s^x for s in gm]
    ok=set()
    if p<300:
        sqs={i*i%p:i for i in range(p)};E={None}
        for x in range(p):
            y=sqs.get(x*(x*x+B*x+C)%p)
            if y is None:continue
            E.add((x,y));E.add((x,-y%p))
        if p not in ps and pow(32*N,-1,p) in six:ok.add(None)
        for Q in E-{None}:
            u=Q[0]*pow(A,-1,p)%p
            if u not in sqs:continue
            v=((u+a*a)*(u*u+14*a*a*u+a**4)+32*b**6)%p
            if (p in ps and v==0) or (p not in ps and v*pow(32*N,-1,p)%p in six):ok.add(Q)
        @lru_cache(None)
        def halves(P):return frozenset(R for R in E if add(R,R)==P)
    else:
        assert p in ps
        ff=f'(x^2+{a}^2)*(x^4+14*{a}^2*x^2+{a}^4)+32*{b}^6'
        for c in rootsof(ff,p):
            for y in roots(d*(a*a*(a*a+3*c*c)**2+32*b**6)):
                ok.add((A*c*c%p,A*c*y%p))
        @lru_cache(None)
        def halves(P):
            if P is None:return frozenset([None]+[(t,0) for t in torsroots])
            f=f'(x^2-{C})^2-4*{P[0]}*x*(x^2+{B}*x+{C})'
            h=set()
            for x in rootsof(f,p):
                for y in roots(x*(x*x+B*x+C)):
                    if add((x,y), (x,y))==P:h.add((x,y))
            return frozenset(h)
    rpts=[reduction(z) for z in row['points']]+[(0,0)]
    @lru_cache(None)
    def get(coeff):
        Q=None
        for k,v in zip(coeff,rpts):Q=add(Q,mul(v,k))
        return Q
    @lru_cache(None)
    def filter_(coeff,lev):
        v=get(coeff)
        o={add(Q,neg(v)) for Q in ok}
        for i in range(lev):
            o=set().union(*(halves(x) for x in o))
            if not o:break
        q={cls(x) for x in o}
        return {j for j,k in enumerate(gm) if k in q}
    return p,gm,[cls(G) for G in rpts],filter_
def run(r,depth=3):
    d,a,b=r['row'][:3];i=r['index'];N,pr,es=seeds[i];ps={p for p,e in zip(pr,es) if e%6}
    row=json.loads((HERE/f'quartic-{d}-{a}-{b}.json').read_text())
    gs=[g for p in [*primerange(5,200),*sorted(x for x in ps if x>=200)] if (g:=create(row,N,ps,p))]
    nc=len(row['maps']);n=len(gs[0][2]);masks=set(range(1<<nc))
    known={}
    for coeff in product((0,1),repeat=n):
        y=masks.copy()
        for p,gm,k,f in gs:
            c=0
            for use,cl in zip(coeff,k):
                if use:c^=cl
            y&={j for j,z in enumerate(gm) if c==z}
        assert y
        if len(y)==1:known[y.pop()]=coeff
    leaves=[];levels=[]
    cur=[(0,)*n]
    for k in range(depth+1):
        end=[]
        for coeff in cur:
            alive=masks.copy();seen=[]
            for p,gm,im,f in gs:
                h=alive&f(coeff,k)
                if h!=alive:seen.append([p,sorted(h)])
                alive=h
                if not alive:break
            end.append(dict(coeff=coeff,stages=seen,survive=sorted(alive)))
            for j in alive:
                if j not in known or k==depth:leaves.append([coeff,k,j])
        levels.append(end);cur=[]
        for e in end:
            for g in e['survive']:
                if g not in known:continue
                cur.append(tuple(x+2**k*y for x,y in zip(e['coeff'],known[g])))
        # 2 times the 2-torsion point is zero.
        cur=list(dict.fromkeys(tuple([*z[:-1],z[-1]%2]) for z in cur))
        if not cur:break
    return dict(row=r['row'],index=i,known=known,levels=levels,leaves=leaves)
if __name__=='__main__':
    H=int(sys.argv[1]);rs=[r for r in json.loads((HERE/f'live-{H}.json').read_text()) if r['failed_place'] is None]
    for r in rs:
        z=run(r);print(z['row'][:3],z['index'],len(z['leaves']),flush=True)
        (HERE/('tree-{}-{}-{}-{}.json'.format(*r['row'][:3],r['index']))).write_text(json.dumps(z,separators=(',',':'))+'\n')
