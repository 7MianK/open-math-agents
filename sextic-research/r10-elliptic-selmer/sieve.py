"""Two independent elliptic Kummer constraints on the homogeneous fixed-sum sextic."""
import json
import os
import shutil
import subprocess
import sys
from functools import cache
from pathlib import Path

from sympy import Poly, primerange, symbols

ROOT = Path(__file__).resolve().parent
GP = os.getenv("GP") or shutil.which("gp") or "/tmp/sextic-pari/usr/bin/gp"


def models(a, b, n):
    k = 32*n
    q = a**6+32*b**6
    return [[15*a*a*k, 15*a**4*k*k, q*k**3],
            [15*a**4*k, 15*a*a*q*k*k, q*q*k**3]]


def generate(model, certify=True, timeout=90):
    a2, a4, a6 = model
    check = "bnfcertify(T[3][i])" if certify else "0"
    code = f"""
E=ellinit([0,{a2},0,{a4},{a6}]); T=ellrankinit(E); C=ell2cover(T);
print(vector(#T[3],i,[T[3][i].disc,{check}]));
print(vector(#C,i,[Vecrev(C[i][1]),Vecrev(substpol(simplify(C[i][2][1]*y^2),y^2,C[i][1])),Vecrev(substpol(simplify(C[i][2][2]*y^3),y^2,C[i][1]))]));
"""
    proc = subprocess.run([GP,"-fq","-s","192M"], input=code, text=True, capture_output=True, timeout=timeout)
    if proc.returncode or proc.stderr:
        raise RuntimeError(proc.stderr)
    fields, covers=map(json.loads,proc.stdout.splitlines())
    assert not certify or all(ok==1 for disc,ok in fields)
    check_polynomials(model,covers)
    return dict(model=model,fields=fields,covers=covers)


def check_polynomials(model,covers):
    a2,a4,a6=model
    x=symbols('x')
    for coeffs in covers:
        H,A,B=[Poly.from_list(c[::-1],x) for c in coeffs]
        assert (B**2-A**3-a2*A**2*H-a4*A*H**2-a6*H**3).is_zero


def value(coeffs,x,p):
    n=0
    for elem in reversed(coeffs):
        n=(elem+n*x)%p
    return n


@cache
def powers(p):
    return ({i*i%p:i for i in reversed(range(p))},{pow(i,6,p) for i in range(p)})


def signature(X,roots,model,p):
    if X is None:
        return 0
    a2,a4,a6=model
    chars=0
    for i,e in enumerate(roots):
        v=(X-e)%p if (X-e)%p else (3*e*e+2*a2*e+a4)%p
        assert v
        chars|=int(pow(v,(p-1)//2,p)!=1)<<i
    return chars


def local_basis(data,p):
    a2,a4,a6=model=data['model']
    discr=a2*a2*a4*a4-4*a4**3-4*a2**3*a6-27*a6*a6+18*a2*a4*a6
    if not discr%p:
        return None
    roots=[x for x in range(p) if ((x+a2)*x*x+a4*x+a6)%p==0]
    squares,_=powers(p)
    traces=[]
    labels=[0]
    for H,A,B in data['covers']:
        for t in range(p):
            y=squares.get(value(H,t,p))
            if not y: continue
            X=value(A,t,p)*pow(y,-2,p)%p
            Y=value(B,t,p)*pow(y,-3,p)%p
            assert (Y*Y-((X+a2)*X*X+a4*X+a6))%p==0
            s=signature(X,roots,model,p)
            traces.append([t,y])
            labels.extend([c^s for c in labels])
            break
        else: return None
    return labels,roots,traces


def at_prime(a,b,n,curves,p,d=None):
    q=a**6+32*b**6
    k=32*n
    if k*q%p==0: return None
    bases=[local_basis(cv,p) for cv in curves]
    if any(bb is None for bb in bases):return None
    sq,six=powers(p)
    ok={k*u%p for u in six}
    source=[]
    for c in range(p):
        u=c*c%p
        f=((u+15*a*a)*u*u+15*a**4*u+q)%p
        if f not in ok:continue
        if d is not None and d*(a*a*(a*a+3*u)**2+32*b**6)%p not in sq:continue
        source.append([k*u%p, (k*q*pow(u,-1,p)%p if u else None)])
    if 1 in ok and (d is None or 9*d*a*a%p in sq):
        source.append([None,0])
    allowed=set()
    for xs in source:
        sig=tuple(signature(X,bb[1],cv['model'],p) for X,bb,cv in zip(xs,bases,curves))
        allowed.add(sig)
    pair=[(i,j) for i,x in enumerate(bases[0][0]) for j,y in enumerate(bases[1][0]) if (x,y) in allowed]
    return dict(p=p,allowed=sorted(pair),local_points=[bb[2] for bb in bases])


def run(a,b,n,limit=450,d=None,curves=None):
    if curves is None:curves=[generate(m) for m in models(a,b,n)]
    sizes=[2**len(c['covers']) for c in curves]
    rem={(i,j) for i in range(sizes[0]) for j in range(sizes[1])}
    used=[]
    for p in primerange(5,limit+1):
        p=int(p)
        rr=at_prime(a,b,n,curves,p,d)
        if rr is None:continue
        new=rem.intersection(map(tuple,rr['allowed']))
        if new!=rem:
            rr['remaining']=sorted(new)
            used.append(rr)
        rem=new
        if not rem:break
    return dict(a=a,b=b,N=n,d=d,curves=curves,used=used,remaining=sorted(rem))

if __name__=='__main__':
    a,b,n=map(int,sys.argv[1:4])
    print(json.dumps(run(a,b,n,int(sys.argv[4]) if len(sys.argv)>4 else 450),separators=(',',':')))
