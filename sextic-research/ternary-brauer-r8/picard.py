"""Corn–Nakahara basis, intersection matrices by degree-five linear algebra."""
from functools import cache
from math import prod
import os
import sympy as sy

p = int(os.environ.get("BRAUER_PRIME", 109))
assert sy.isprime(p)
s0 = next(i for i in range(p) if i**3 % p == 2)
z0 = next(i for i in range(1,p) if (i**4-i**2+1)%p == 0)
x,y,z = sy.symbols("x y z")

def poly(t):
    return tuple((m,int(a)%p) for m,a in sy.Poly(t,x,y,z,modulus=p).terms() if a)

def basis(s,w,sign=1):
    t=(w+pow(w,-1,p))%p
    a=2*w*(2-w*w)*w**4*pow(3,-1,p)%p
    c=w*(w*w-2)*pow(3,-1,p)%p
    r=-t*w*(w*w-2)%p
    v=-2*t*w*w%p
    ds = [(y-pow(w,2*i+1,p)*z,x**3) for i in range(1,6)]
    ds += [(z-pow(w,2*i+3,p)*x,y**3) for i in range(6,10)]
    ds += [(x-pow(w,2*i+7,p)*y,z**3) for i in range(10,13)]
    ds += [(y-w**3*z,-x**3)]
    f=s*(1-2*w**2)*x**2*y+(1-2*w**2)*y**3
    ds += [(x**2+s*s*y*y+z*z,f),(w**4*x*x+w**4*s*s*y*y+z*z,f)]
    def pat(i,j):return -3*i**3+s*(2-4*w*w)*i*i*j+3*s*s*i*j*j+(2*w*w-1)*j**3
    ds += [(-2*x*x+s*(1-2*w*w)*x*y+s*s*y*y+z*z,pat(x,y))]
    ds += [(s*s*w**4*x*x+s*(w*w+1)*x*y-2*w**4*y*y+z*z,
            (1-2*w*w)*x**3-3*s*s*x*x*y+s*(4*w*w-2)*x*y*y+3*y**3)]
    ds += [(x*x-2*y*y+s*(1-2*w*w)*y*z+s*s*z*z,pat(y,z)),
           (x*x+2*w*w*y*y+s*(w*w-2)*y*z-s*s*w*w*z*z,pat(y,z)),
           (a*x*x+c*(y*y+z*z)+y*z,r*x**3+v*x*y*z)]
    out=[]
    for h,f in ds:
        ph=sy.Poly(h,x,y,z,modulus=p).monic()
        if ph.total_degree()==2:
            assert int(sy.hessian(ph.as_expr(),(x,y,z)).det())%p
        pf=sy.Poly(sign*f,x,y,z,modulus=p).rem(ph)
        # Each graph cuts out an actual section over its line or conic.
        square=sy.Poly(x**6+y**6+z**6,x,y,z,modulus=p)-pf**2
        assert square.rem(ph).is_zero, (len(out)+1,s,w)
        out.append((poly(ph.as_expr()),poly(pf.as_expr())))
    return tuple(out)

@cache
def mons(d):
    return tuple((i,j,d-i-j) for i in range(d+1) for j in range(d-i+1))
@cache
def degree_five_rows(f):
    if not f:return ()
    d=sum(f[0][0])
    pos={m:i for i,m in enumerate(mons(5))}
    result=[]
    for a in mons(5-d):
        r=[0]*len(pos)
        for m,v in f:
            r[pos[tuple(x+y for x,y in zip(a,m))]]=v
        result.append(tuple(r))
    return tuple(result)

def rowrank(rows,q):
    piv={}
    for rr in rows:
        r=list(rr)
        for i,a in enumerate(r):
            if not a:continue
            if i not in piv:
                b=pow(a,-1,q);piv[i]=[c*b%q for c in r];break
            u=piv[i]
            for j in range(i,len(r)):r[j]=(r[j]-a*u[j])%q
    return len(piv)

def minus(f,g):
    m=dict(f)
    for t,a in g:m[t]=(m.get(t,0)-a)%p
    return tuple((t,a) for t,a in sorted(m.items(),reverse=True) if a)

@cache
def intersect(a,b):
    h,f=a; k,g=b
    if h==k:
        if f==g:return -2
        assert not minus(f, tuple((t,-v%p) for t,v in g))
        return sum(h[0][0])**2+2
    eq=degree_five_rows(h)+degree_five_rows(k)+degree_five_rows(minus(f,g))
    return 21-rowrank(eq,p)

def scale_poly(data,factors):
    return tuple((m, a*prod(pow(scale,degree,p) for scale,degree in zip(factors,m))%p) for m,a in data)

def transform(ds,factors):
    res=[]
    for h,f in ds:
        h=scale_poly(h,factors);u=pow(h[0][1],-1,p)
        h=tuple((m,v*u%p) for m,v in h)
        res.append((h,scale_poly(f,factors)))
    return tuple(res)

def smith_group(mats):
    from sympy.matrices.normalforms import smith_normal_form
    ident=sy.eye(20)
    stacked=sy.Matrix.vstack(*(G-ident for G in mats))
    diag=smith_normal_form(stacked,domain=sy.ZZ).diagonal()
    return tuple(abs(int(n)) for n in diag if abs(n)>1),list(diag).count(0)

def run_all():
    ds=basis(s0,z0)
    gram=sy.Matrix(20,20,lambda i,j:intersect(ds[i],ds[j]))
    assert gram.det()==-432, gram.det()
    inv=gram.inv(); ident=sy.eye(20)
    def action(other):
        P=sy.Matrix(20,20,lambda i,j:intersect(ds[i],other[j]))
        g=inv*P
        assert all(t.is_Integer for t in g) and g.T*gram*g==gram
        return g
    g3=action(basis(s0*pow(z0,4,p)%p,z0)); z5=basis(s0,pow(z0,5,p));z7=basis(s0,pow(z0,7,p))
    deck=action(basis(s0,z0,-1))
    a=action(z5);b=action(z7)
    h=ident.col(0)+ident.col(12)
    assert deck==h*(h.T*gram)-ident
    equal=[g3,a,b,deck]
    branch=[g3,action(transform(z5,(pow(z0,4,p),pow(z0,4,p),1))),
            action(transform(z7,(pow(z0,6,p),pow(z0,6,p),1))),
            action(transform(ds,(1,1,pow(z0,2,p))))]
    for tag,M,orders in [('equal',equal,[3,2,2,2]),('other',branch,[3,2,2,6])]:
        assert all(g**n==ident for g,n in zip(M,orders))
        group, free=smith_group(M)
        assert free==1 and group==((2,2,2) if tag=="equal" else (2,))
        print(tag,"H1 invariant factors",group,"invariant Picard rank",free,flush=True)
    print("split prime",p,"cube root",s0,"twelfth root",z0,"Gram determinant",gram.det(),flush=True)

if __name__=='__main__':run_all()
