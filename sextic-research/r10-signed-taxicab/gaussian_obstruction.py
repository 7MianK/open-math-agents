"""Test projective Gaussian sixth-power allocations at all place types."""
from pathlib import Path
from math import gcd
from sympy import primerange
import json
from gaussian import reps,corn,power,mult
here=Path(__file__).resolve().parent

def coord(A,B,x,y,m):
    t,w=power((x,y),6)
    return (A*t-B*w)%m,(A*w+B*t)%m

def elementary(A,B,fac):
    out=[]
    for p in primerange(2,1000):
        mod=128 if p==2 else 729 if p==3 else p
        cub={pow(i,3,mod) for i in range(mod)}
        def fine(x,y):
            re,im=coord(A,B,x,y,mod)
            return re in cub and im in cub
        if not any(fine(x,1) for x in range(mod)) and not any(fine(1,y) for y in range(0,mod,p)):
            out.append(int(mod));break
    for p,e in fac:
        if p%12!=1:continue
        assert e%3!=0
        c,d=corn(p); root=c*pow(d,-1,p)%p
        a,b=(A+B*root)%p,(A-B*root)%p
        assert (a==0)!=(b==0)
        nonzero=a or b
        q=nonzero*pow(2,-1,p)%p
        if pow(q,(p-1)//3,p)!=1:out.append(str(p))
    return out

def main():
    for u,v,f,R,Rbig in json.loads((here/'gaussian.json').read_text()):
        allocations=reps(f)
        print('u,v',u,v,'allocations',len(allocations))
        for k,(a,b) in enumerate(allocations):
            assert a*a+b*b==R
            res=elementary(a,b,f)
            print(' allocation',k,'witness moduli',res)
            
if __name__=='__main__':main()
