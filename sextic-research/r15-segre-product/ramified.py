"""Necessary sixth-residue tests across the two coprime factors at all ramified primes."""
from functools import cache
from pathlib import Path
from sympy import sqrt_mod
import json,sys
from common_ratios import representatives
from free_second import factors,split,joint


def emul(z,w,p):
    return tuple(k%p for k in joint.emul(z,w))


def epow(z,n,p):
    a=(1,0)
    while n:
        if n&1:a=emul(a,z,p)
        z=emul(z,z,p);n//=2
    return a


@cache
def cube_roots(p):
    r=int(sqrt_mod(-3,p));i=pow(2,-1,p)
    return ((-1+r)*i%p,(-1-r)*i%p)


def eisen(p,beta):
    """p|u²+v², beta accounts for the coprime quartic factor."""
    a,b=beta
    if p%3==2:
        ratio=emul((1,-1),epow((a%p,b%p),p*p-2,p),p)
        return epow(ratio,(p*p-1)//6,p)==(1,0)
    w,w2=cube_roots(p)
    x=(1-w)*pow((a+b*w)%p,-1,p)%p
    y=(1-w2)*pow((a+b*w2)%p,-1,p)%p
    return pow(x,(p-1)//2,p)==1 and pow(x*pow(y,-1,p)%p,(p-1)//6,p)==1


@cache
def quartic_roots(p):
    s=int(sqrt_mod(-3,p));inv2=pow(2,-1,p)
    roots=[int(x) for q in ((1+s)*inv2%p,(1-s)*inv2%p) for x in sqrt_mod(q,p,all_roots=True)]
    assert len(roots)==4 and all((x**4-x*x+1)%p==0 for x in roots)
    return roots


def gaussian(p,alpha):
    """p divides u⁴−u²v²+v⁴, alpha accounts for the coprime quadratic factor."""
    i=int(sqrt_mod(-1,p));a,b=alpha
    weight=(a-i*b)*pow((a+i*b)%p,-1,p)%p
    return any(pow((z+i)*pow((z-i)%p,-1,p)*weight%p,(p-1)//6,p)==1 for z in quartic_roots(p))


def screen(A,B,fac,verbose=False):
    gs,es=representatives(A,B,fac);trace=[]
    for p,_ in fac:
        if p<=3:continue
        if A%p==0:
            before=len(es);es=[g for g in es if eisen(p,g)]
            if len(es)<before:trace.append(('Eisenstein',p,before,len(es)))
        else:
            assert B%p==0 and p%12==1
            before=len(gs);gs=[g for g in gs if gaussian(p,g)]
            if len(gs)<before:trace.append(('Gaussian',p,before,len(gs)))
        if not gs or not es:break
    return gs,es,trace


def controls():
    for u,v in [(1,2),(3,5),(9,13),(44,117),(356,2049)]:
        fac=[(p,e%6) for p,e in factors(u**6+v**6).items() if e%6]
        A=1;B=1
        for p,e in fac:
            if (u*u+v*v)%p==0:A*=p**e
            else:B*=p**e
        gs,es,_=screen(A,B,fac)
        assert gs and es,(u,v)
    print('five planted distinct pairs passed all ramified-prime tests',flush=True)


if __name__=='__main__':
    controls()
    for path in sys.argv[1:]:
        for line in Path(path).read_text().splitlines():
            d=json.loads(line)
            for A,B in d['branches']:
                gs,es,trace=screen(A,B,d['factors'])
                print(json.dumps(dict(u=d['u'],v=d['v'],A=A,B=B,trace=trace,survivors=len(gs)*len(es))),flush=True)
