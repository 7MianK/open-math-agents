"""Prove independence of all ten points by ten finite good-reduction characters."""
from pathlib import Path
from math import isqrt
from operator import inv
from source import data
import sys,json
def primes(n):
    return [p for p in range(5,n+1) if all(p%q for q in range(2,isqrt(p)+1))]
def operations(p,a4,a6):
    def add(A,B):
        if A is None:return B
        if B is None:return A
        x,y=A;u,v=B
        if x==u:
            if y!=v or (2*y+x+1)%p==0:return None
            m=(3*x*x+2*x+a4-y)*pow(2*y+x+1,-1,p)%p
        else:m=(v-y)*pow(u-x,-1,p)%p
        X=(m*m+m-1-x-u)%p
        return X,(m*(x-X)-y-X-1)%p
    def mul(P,n):
        out=None
        while n:
            if n&1:out=add(out,P)
            P=add(P,P);n//=2
        return out
    def card():
        R={t*t%p for t in range(1,p)}
        return 1+sum(2 if (D:=(x*x*x*4+5*x*x+(4*a4+2)*x+4*a6+1)%p) in R else int(D==0) for x in range(p))
    return mul,card
def profile(rows,l):
    basis={}
    for row in rows:
        r=list(row)
        for k,u in sorted(basis.items()):r=[(a-r[k]*b)%l for a,b in zip(r,u)]
        k=next((j for j,t in enumerate(r) if t),None)
        if k is not None:basis[k]=[b*pow(r[k],-1,l)%l for b in r]
    return len(basis)
def main(fp):
    a4,a6,T,G=data(fp)
    b2,b4,b6=5,2*a4+1,4*a6+1;b8=(b2*b6-b4*b4)//4
    disc=-b2*b2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
    for ell in (2,3,7):
        out=[];rows=[]
        for p in primes(1000):
            if p==ell or disc%p==0:continue
            mul,card=operations(p,a4%p,a6%p);N=card()
            if N%ell or N%(ell*ell)==0:continue
            pts=[mul((x%p,y%p),N//ell) for x,y in G]
            Q=next((a for a in pts if a is not None),None)
            if Q is None:continue
            cmap={mul(Q,i):i for i in range(ell)};v=[cmap[g] for g in pts]
            if profile(rows+[v],ell)>len(rows):
                rows.append(v);out.append([p,N,v])
                if len(rows)==10:break
        print('ell',ell,'rank',len(rows),'primes',[r[0] for r in out])
        if len(rows)==10:
            Path('independence.json').write_text(json.dumps(dict(ell=ell,characters=out)))
            return
    raise AssertionError('no independence certificate')
if __name__=='__main__':main(sys.argv[1])
