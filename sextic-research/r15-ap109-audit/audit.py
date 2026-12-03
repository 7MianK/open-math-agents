"""Tangent-square descent in canonical residual polynomial factors and a separately built S-unit basis."""
from pathlib import Path
from itertools import product
from fractions import Fraction
from math import gcd
import json
from sympy import Poly, symbols
from sympy.utilities.exceptions import SymPyDeprecationWarning
import warnings
warnings.simplefilter("ignore",SymPyDeprecationWarning)
HERE=Path(__file__).resolve().parent
disc,cl,G,U,V,gamma=json.loads((HERE/'basis.json').read_text())
T=symbols('T')
f=T**3+30*T**2+60*T+12
def factors(p):
    return sorted([(tuple(int(i)%p for i in reversed(h.all_coeffs())),e) for h,e in Poly(f,T,modulus=p).factor_list()[1]],key=lambda he:(len(he[0]),he[0]))

class Field:
    def __init__(self,p,m):
        self.p=p;self.m=m;self.degree=len(m)-1
        self.theta=(-m[0]%p,0) if self.degree==1 else (0,1)
        self.elts=[(a,b) for a in range(p) for b in (range(p) if self.degree==2 else [0])]
        self.sqs={self.mul(x,x):x for x in self.elts};self.cubes={self.mul(self.mul(x,x),x) for x in self.elts}
    def add(self,x,y):return ((x[0]+y[0])%self.p,(x[1]+y[1])%self.p)
    def scale(self,a,x):return (a*x[0]%self.p,a*x[1]%self.p)
    def mul(self,x,y):
        a,b=x;c,d=y;p=self.p
        if self.degree==1:return (a*c%p,0)
        return ((a*c-b*d*self.m[0])%p,(a*d+b*c-b*d*self.m[1])%p)
    def value(self,r):
        a,b,c,t,*_=r
        return self.scale(pow(t,-1,self.p),self.add((a,0),self.add(self.scale(b,self.theta),self.scale(c,self.mul(self.theta,self.theta)))))
    def char(self,w):
        assert w!=(0,0)
        return int(w not in self.sqs)

def good(p,pointbase=None):
    FF=[Field(p,m) for m,e in factors(p)];zero=(0,0)
    uu,vv=(U,V) if pointbase is None else pointbase
    groups=[]
    for F in FF:
        g=F.value(gamma);u=F.value(uu);v=F.value(vv)
        h2={F.mul(g,F.mul(h,h)):h for h in F.elts}
        groups.append((F,g,u,v,h2))
    basis=[sum(F.char(F.value(r))<<i for i,F in enumerate(FF)) for r in G]
    allowed=set();kept_dirs=[];zero_ct=0
    for d,z in [(x,1) for x in range(p)]+[(1,0)]:
        data=[]
        for F,g,u,v,h2 in groups:
            b=F.add((2*d*d,0),F.scale(-z*z,F.theta))
            if b not in h2:break
            h=h2[b]
            common=F.add(F.scale(2*d,u),F.scale(-2*z,F.mul(F.theta,v)))
            l0=F.add(common,F.scale(-2,F.mul(g,h)));l1=F.add(common,F.scale(2,F.mul(g,h)))
            options=[]
            for l,other in [(l0,l1),(l1,l0)]:
                if l==zero:
                    zero_ct+=1
                    assert other!=zero
                    options.append(F.char(F.mul(other,F.scale(2,F.theta))))
                else:options.append(F.char(l))
            data.append((h,options))
        if len(data)!=len(FF):continue
        if not any(all(F.scale(k,h) in F.cubes for F,(h,opt) in zip(FF,data)) for k in range(1,p)):continue
        kept_dirs.append((d,z))
        for v in product(*(opt for h,opt in data)):
            mask=sum(a<<i for i,a in enumerate(v))
            gauge=sum((F.degree%2)<<i for i,F in enumerate(FF))
            allowed.update([mask,mask^gauge])
    return basis,allowed,kept_dirs,zero_ct

def vp(x,p):
    assert x!=0
    e=0
    while x%p==0:x//=p;e+=1
    return e

def values(r,p):
    a,b,c,den,norm,nd=r
    fac=factors(p);vs=[None]*len(fac)
    for i,(m,e) in enumerate(fac):
        if e!=1 or len(m)!=2:continue
        w=-m[0]%p
        M=p
        while (a+b*w+c*w*w)%M==0:
            xval=w**3+30*w*w+60*w+12
            w+=M*((-(xval//M)*pow(3*w*w+60*w+60,-1,p))%p)
            M*=p
        vs[i]=vp(a+b*w+c*w*w,p)-vp(den,p)
    left=[i for i,v in enumerate(vs) if v is None]
    if left:
        assert len(left)==1
        i=left[0]
        n=vp(norm,p)-vp(nd,p)-sum((len(m)-1)*v for (m,e),v in zip(fac,vs) if v is not None)
        deg=len(fac[i][0])-1
        assert n%deg==0
        vs[i]=n//deg
    assert sum((len(m)-1)*v for (m,e),v in zip(fac,vs))==vp(norm,p)-vp(nd,p)
    return vs

def bad(p):
    fac=factors(p)
    gv=values(gamma,p);uv=values(U,p);tv=values(V,p)
    eligible=[i for i,x in enumerate(gv) if x==0]
    def pack(allv):return sum((allv[i]%2)<<j for j,i in enumerate(eligible))
    basis=[pack(values(r,p)) for r in G]
    m=pack([min(0,u,v) for u,v in zip(uv,tv)])
    ram=pack([e for f,e in fac])
    return basis,{m,m^ram},dict(factors=fac,gamma=gv,u=uv,t=tv,unit_indices=eligible)

def image(w,cols):
    y=0
    for i,s in enumerate(cols):
        if (w>>i)&1:y^=s
    return y

def main():
    live=list(range(1<<len(G)))
    result=[]
    for p in [23,43,103,5,19,3391,740945129]:
        if p in (23,43,103):
            vec,allowed,directions,zeros=good(p)
            extra=dict(factors=factors(p),directions=directions,zeros= zeros)
        else:vec,allowed,extra=bad(p)
        live=[w for w in live if image(w,vec) in allowed]
        assert len(live)%256==0
        result.append([p,vec,sorted(allowed),len(live),len(live)//256,extra])
        print(p,len(live),len(live)//256,sorted(allowed),flush=True)
    assert not live
    (HERE/'verified.json').write_text(json.dumps(result)+'\n')
if __name__=='__main__':main()
