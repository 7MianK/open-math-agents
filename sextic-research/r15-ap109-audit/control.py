"""Independent acceptance test of the planted progression by residue polynomial arithmetic."""
from functools import reduce
from pathlib import Path
from sympy import primerange
from audit import factors,values
import json
HERE=Path(__file__).resolve().parent
G,ex,gamma,u,t,j=json.loads((HERE/'control-basis.json').read_text())
S={2,3,5,19,103,197,397,3391}

class Residues:
    def __init__(self,p,m):self.p=p;self.m=m;self.n=len(m)-1
    def reduce(self,v):
        a=list(v)+[0]*max(0,self.n-len(v))
        while len(a)>self.n:
            w=a.pop()
            for i in range(self.n):a[len(a)-self.n+i]-=w*self.m[i]
        return tuple(l%self.p for l in a)
    def mul(self,a,b):
        c=[0]*(2*self.n-1)
        for i,v in enumerate(a):
            for k,w in enumerate(b):c[i+k]+=v*w
        return self.reduce(c)
    def pow(self,a,k):
        v=self.reduce([1])
        while k:
            if k%2:v=self.mul(v,a)
            a=self.mul(a,a);k//=2
        return v
    def lin(self,*terms):
        return self.reduce([sum(c*v[k] for c,v in terms) for k in range(self.n)])
    def elt(self,r):
        vs=r[:3];h=pow(r[3],-1,self.p)
        return self.reduce([h*a for a in vs])
    def char(self,a):
        assert any(a)
        return self.pow(a,(self.p**self.n-1)//2)==self.reduce([-1])

def local(p):
    chk=[]
    if p not in S:
        for m,e in factors(p):
            F=Residues(p,m);one=F.reduce([1]);theta=F.reduce([0,1])
            assert e==1
            d=3*pow(4,-1,p)%p
            h=F.reduce([pow(4,-1,p)])  # Projective chart z=1.
            target=F.lin((2*d*d,one),(-1,theta))
            assert target==F.mul(F.elt(gamma),F.mul(h,h))
            assert F.lin((4,h))==one                         # common rational cube gauge
            ell=F.lin((2*d,F.elt(u)),(-2,F.mul(F.elt(gamma),h)),(-2,F.mul(theta,F.elt(t))))
            assert F.lin((4,ell))==F.elt(j)                 # original projective tangent value
            expect=sum(int(F.char(F.elt(g)))*(v%2) for g,v in zip(G,ex))%2
            assert expect==F.char(ell)                    # chart scale 4 is a square
            chk.append(expect)
        return 'unit',chk
    gv=values(gamma,p);uv=values(u,p);tv=values(t,p);jv=values(j,p)
    gens=[values(g,p) for g in G]
    for k,g in enumerate(gv):
        if g:continue
        expect=sum(v*a[k] for v,a in zip(ex,gens))%2
        assert expect==jv[k]%2==min(0,uv[k],tv[k])%2
        chk.append([k,expect,uv[k],tv[k]])
    return 'valuation',chk

if __name__=='__main__':
    out={}
    for p in sorted(set(primerange(5,301))|{397,3391}):
        out[p]=local(p)
    assert len(out)==62 and out[397][0]=='valuation'
    assert any(min(z[2:])<0 for z in out[397][1])
    (HERE/'control-places.json').write_text(json.dumps(out)+'\n')
    print(len(out),'places accepted',sum(v[0]=='unit' for v in out.values()),'good',sum(v[0]=='valuation' for v in out.values()),'valuation')
    print('397: gamma-unit components, parity, tangent valuations',out[397][1])
