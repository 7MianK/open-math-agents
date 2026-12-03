"""Certify the ternary discriminants, all recorded p-adic witnesses and integral changes of model."""
from pathlib import Path
from math import prod
import json
from sympy import Matrix, Poly, symbols, factorint

ROOT = Path(__file__).resolve().parent
V = symbols('x y z')
PRIMES = (2,3,5,17,3391,740945129,22713910537)


def form(cs):
    return Poly(sum(c*prod(x**e for x,e in zip(V,(a,b,d)))
                    for a,b,d,c in cs),*V)


def resultant(f):
    # Macaulay's resultant: 3 quadrics, monomials of degree 4.
    ms=[(i,j,4-i-j) for i in range(5) for j in range(5-i)]
    rows=[]
    for m in ms:
        i=next(k for k,a in enumerate(m) if a>=2)
        g=f.diff(i)
        rows.append([g.coeff_monomial(tuple(b-a+2*(j==i) for j,(a,b) in enumerate(zip(m,n))))
            if all(b>=a-2*(j==i) for j,(a,b) in enumerate(zip(m,n))) else 0 for n in ms])
    matrix=Matrix(rows)
    es=[i for i,m in enumerate(ms) if sum(a>=2 for a in m)>=2]
    r=matrix.det()/matrix.extract(es,es).det()
    assert r.is_Integer and r
    return abs(int(r))


def val(n,p):
    if n==0:return float('inf')
    v=0
    while n%p==0:n//=p;v+=1
    return v


def main():
    data=[json.loads(s)[2] for s in (ROOT/'models.txt').read_text().splitlines() if s.startswith('["model"')]
    minima=[json.loads(s) for s in (ROOT/'minimal.jsonl').read_text().splitlines()]
    local=[json.loads(s) for s in (ROOT/'local.txt').read_text().splitlines()]
    assert len(data)==len(minima)==3 and len(local)==21
    for i,cs in enumerate(data):
        F=form(cs);R=resultant(F)
        leftover=R
        for p in PRIMES:leftover//=p**val(leftover,p)
        assert leftover==1
        exponents=[val(R,p) for p in PRIMES]
        print('index',i,'gradient resultant exponents at bad primes',exponents)
        for h,(p,_) in enumerate(zip(PRIMES,exponents)):
            n,q,(v,k,va,da)=local[7*i+h]
            assert n==i and q==p and any(a%p for a in v)
            xs=dict(zip(V,v))
            a=int(F.as_expr().subs(xs));d=int(F.diff(k-1).as_expr().subs(xs))
            assert val(a,p)==va and val(d,p)==da and va>2*da
        row=minima[i]
        M=Matrix(row['matrix']);den=row['scalar'];fm=form(row['coefficients'])
        subs=M*Matrix(V)
        assert F.as_expr().subs(dict(zip(V,subs)),simultaneous=True).expand()==den*fm.as_expr()
        assert R//resultant(fm)==(den//abs(M.det()))**12==255**12
    print('Three covariants, 21 Hensel certificates, three global minimizations verified.')


if __name__=='__main__':main()
