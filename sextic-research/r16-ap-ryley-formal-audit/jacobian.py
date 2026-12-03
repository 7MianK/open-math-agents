"""Independent count, genus-two divisor arithmetic and first-order integral at 7."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import sympy as sy

X=sy.Symbol("X")
F=X**5+45*X**4+675*X**3+3888*X**2+8748*X+6561
def Fp(x):return ((((x+45)*x+675)*x+3888)*x*x+8748*x+6561)

class Jacobian:
    def __init__(self,p=0):
        self.p=p
        self.poly=lambda v: sy.Poly(v,X,**({'modulus':p} if p else {'domain':sy.QQ}))
        self.f=self.poly(F)
        self.identity=(self.poly(1),self.poly(0))

    def point(self,x,y):
        return self.poly(X-x),self.poly(y)

    def add(self,P,Q):
        if P==self.identity:return Q
        if Q==self.identity:return P
        u,v=P;s,t=Q
        l,r,h=sy.gcdex(u,s)
        m,n,d=sy.gcdex(h,v+t) if v+t else (self.poly(1),self.poly(0),h)
        U=(u*s).exquo(d*d)
        V=((m*l*u*t+m*r*s*v+n*(v*t+self.f)).exquo(d)) % U
        while U.degree()>2:
            U=(self.f-V**2).exquo(U).monic()
            V=(-V)%U
        U=U.monic()
        assert (self.f-V**2)%U==self.poly(0)
        return U,V

    def mul(self,P,n):
        R=self.identity
        while n:
            if n%2:R=self.add(R,P)
            n//=2
            if n:P=self.add(P,P)
        return R


def count(p,k):
    if k==1:
        return 1+sum(1 for a,b in product(range(p),repeat=2) if (b*b-Fp(a))%p==0)
    n=next(a for a in range(2,p) if pow(a,(p-1)//2,p)==p-1)
    def prod2(a,b):
        return ((a[0]*b[0]+n*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
    el=list(product(range(p),repeat=2))
    sq={}
    for a in el:
        k=prod2(a,a);sq[k]=1+sq.get(k,0)
    pt=1
    for a in el:
        b=(1,0)
        for c in [45,675,3888,8748,6561]:
            w=prod2(b,a);b=((w[0]+c)%p,w[1])
        pt+=sq.get(b,0)
    return pt


def check(p):
    c1,c2=[count(p,k) for k in (1,2)]
    size=(c1*c1+c2)//2-p
    J=Jacobian(p)
    out=dict(p=p,C_Fp=c1,C_Fp2=c2,J_Fp=size)
    if p==5:return out
    assert size%19==0 and size%361
    P=J.point(0,81);g=J.mul(P,size//19);G=[J.mul(g,i) for i in range(19)]
    assert g!=J.identity and J.mul(g,19)==J.identity
    pts=[]
    for a,b in product(range(p),repeat=2):
        if (b*b-Fp(a))%p==0:
            pts.append([a,b,G.index(J.mul(J.point(a,b),size//19))])
    out['affine_discrete_logs']=pts
    return out


def coeffs(poly,m):
    def mod(c):
        c=Fraction(c)
        return c.numerator*pow(c.denominator,-1,m)%m
    return [mod(c) for c in reversed(poly.all_coeffs())]


def run():
    out=[check(p) for p in (5,7,13)]
    assert [v['J_Fp'] for v in out]==[32,38,152]
    missing={r[2] for r in out[1]['affine_discrete_logs'] if r[0]==2}
    assert missing=={5,14} and not missing.intersection({0}|{r[2] for r in out[2]['affine_discrete_logs']})
    J=Jacobian()
    P=J.point(0,81);Q=J.point(-18,81)
    U,V=J.add(J.mul(P,38),J.add(P,Q))
    c,d=coeffs(U,49),coeffs(V,49)
    val=lambda coeff,a:sum(v*a**j for j,v in enumerate(coeff))%49
    roots=[i for i in range(49) if val(c,i)==0]
    assert len(roots)==2 and all(val(d,r)%7==81%7 for r in roots)
    dx=[]
    for base in (0,-18):
        (r,)=[r for r in roots if (r-base)%7==0]
        dx.append((r-base)//7%7)
    amp=[sum(x*dx[j] for j,x in enumerate(row))*pow(162,-1,7)%7 for row in [(1,1),(0,-18)]]
    assert amp==[1,5]
    art=dict(group_counts=out,formal_divisor_mod_49=[c,d],roots_mod_49=roots,
             displacements_div_7=dx,log_div_7_mod_7=amp)
    Path(__file__).with_name('jacobian.json').write_text(json.dumps(art,indent=1)+'\n')
    print(art)
if __name__=='__main__':run()
