"""Minimize the three explicit degree-three models at 3, 5, 17 via singular lattices."""
from functools import reduce
from itertools import product
from math import gcd, prod
from pathlib import Path
import json
from sympy import Matrix, Poly, symbols, eye

ROOT=Path(__file__).resolve().parent
x,y,z=V=symbols('x y z')


def primitive(poly):
    coefficients=poly.coeffs()
    d=reduce(gcd, map(int,coefficients))
    return poly.exquo_ground(d),d


def apply(F,T):
    v=T*Matrix(V)
    expr=sum(c*prod(v[j]**m[j] for j in range(3)) for m,c in F.terms())
    return primitive(Poly(expr,*V))


def points(p):
    return [(1,a,b) for a,b in product(range(p),repeat=2)]+[(0,1,a) for a in range(p)]+[(0,0,1)]


def line_lattice(v,p):
    i=next(i for i in range(3) if v[i])
    M=eye(3);M[i,i]=p
    for j in range(3):
        if j!=i:M[i,j]=-v[j]*pow(v[i],-1,p)%p
    return M


def point_lattice(v,p):
    i=next(i for i in range(3) if v[i])
    M=eye(3)*p;M[:,i]=Matrix(v)
    return M


def evaluation(f,w,p):
    return sum(int(a)*prod(pow(b,int(e),p) for b,e in zip(w,es)) for es,a in f.terms())%p


def changes(F,p):
    pts=points(p)
    derivatives=[F]+[F.diff(j) for j in range(3)]
    sing=[w for w in pts if all(evaluation(d,w,p)==0 for d in derivatives)]
    # Try an entire singular line first when it exists.
    for h in pts:
        if sum(sum(a*b for a,b in zip(h,w))%p==0 for w in sing)==p+1:
            yield line_lattice(h,p)
    for w in sing:
        yield point_lattice(w,p)


def minimize(F0,base,p):
    queue=[(F0,base,0)]
    seen=set()
    while queue:
        F,M,depth=queue.pop(0)
        if depth>=5:continue
        for L in changes(F,p):
            R=(M*L).T.lll_transform()[1].T
            L=L*R
            new=M*L
            det=abs(int(L.det()))
            nf,content=apply(F,L)
            if content==p*det:return nf,new
            key=tuple(nf.terms())
            if content==det and key not in seen:
                seen.add(key);queue.append((nf,new,depth+1))
    raise ValueError((p,F0))


def main():
    data=[json.loads(s)[2] for s in (ROOT/'models.txt').read_text().splitlines() if s.startswith('["model"')]
    for i,c in enumerate(data):
        F0=Poly(sum(n*x**a*y**b*z**d for a,b,d,n in c),*V)
        F=F0;M=eye(3)
        for p in (3,5,17):
            F,M=minimize(F,M,p)
        G,d=apply(F0,M)
        assert G==F and d==255*abs(M.det())
        coeff=[[int(a),int(b),int(c),int(n)] for (a,b,c),n in F.terms()]
        print(json.dumps({'i':i,'matrix':[[int(a) for a in row] for row in M.tolist()],
               'scalar':int(d),'coefficients':coeff}, separators=(',',':')),flush=True)


if __name__=='__main__':main()
