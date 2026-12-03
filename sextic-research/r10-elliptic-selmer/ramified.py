"""Local 2-descent using rational two-torsion at an odd prime dividing the twist."""
import json
import subprocess
from fractions import Fraction

from sieve import GP


def gp_roots(poly,p):
    expr='+'.join(f'{v}*x^{i}' for i,v in enumerate(poly))
    r=subprocess.run([GP,'-fq'],input=f'print(Vec(lift(polrootsmod({expr},{p}))));\n',capture_output=True,text=True)
    assert not r.stderr
    return json.loads(r.stdout)


def val(poly,t):
    n=0
    for c in reversed(poly):n=n*t+c
    return n


def derivative(poly,t):
    return val([i*c for i,c in enumerate(poly) if i],t)


def parity(x,p):
    assert x%p
    return int(pow(x%p,(p-1)//2,p)!=1)


def unit(n,p):
    v=0
    assert n
    while n%p==0:n//=p;v+=1
    return v,n%p


def class_of(n,p):
    v,u=unit(n,p)
    return 2*(v%2)+parity(u,p)


def from_basis(curve,poly,roots,k,p):
    rows=[];traces=[]
    for H,A,B in curve['covers']:
        for t in range(1000):
            h=val(H,t)
            if not h:continue
            delta=[]
            for root in roots:
                rr=root
                mod=p
                for i in range(10):
                    v=val(A,t)-h*k*rr
                    if v%mod:
                        delta.append(class_of(v,p));break
                    rr+=mod*(-(val(poly,rr)//mod)*pow(derivative(poly,rr),-1,p)%p)
                    mod*=p
                else:break
            if len(delta)==len(roots):
                rows.append(delta);traces.append(t);break
        else: raise ArithmeticError('no smooth specialization',p)
    labels=[[0]*len(roots)]
    for row in rows:
        labels.extend([[x^y for x,y in zip(s,row)] for s in labels])
    return labels,traces


def prime(row,p):
    a,b,n=(row[k] for k in ('a','b','N'))
    q=a**6+32*b**6;k=32*n
    vk,ku=unit(k,p)
    assert p>2 and vk%6 and q%p
    pols=[[q,15*a**4,15*a*a,1],[q*q,15*a*a*q,15*a**4,1]]
    roots=[gp_roots(poly,p) for poly in pols]
    assert all(derivative(poly,r)%p for poly,rs in zip(pols,roots) for r in rs)
    data=[from_basis(cv,poly,rs,k,p) for cv,poly,rs in zip(row['curves'],pols,roots)]
    possibles=set()
    for u in roots[0]:
        if not u or parity(u,p):continue
        vv=[u,q*pow(u,-1,p)%p]
        sigs=[]
        for poly,rs,v in zip(pols,roots,vv):
            sigs.append(tuple(parity(derivative(poly,r),p) if r==v else 2*(vk%2)+parity(ku*(v-r),p) for r in rs))
        possibles.add(tuple(sigs))
    labels=[[i,j] for i,x in enumerate(data[0][0]) for j,y in enumerate(data[1][0]) if (tuple(x),tuple(y)) in possibles]
    return dict(p=p,roots=roots,specializations=[bb[1] for bb in data],allowed=labels,source_signatures=sorted(possibles),basis_signatures=[bb[0] for bb in data])

if __name__=='__main__':
    r=json.load(open('seed3.json'))
    for p in (19,75265061888692065153457):
        print(json.dumps(prime(r,p)))
