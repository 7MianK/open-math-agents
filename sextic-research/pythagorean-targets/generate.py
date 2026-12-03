"""Choose admissible target cube classes from actual rational right triangles."""
from math import gcd
from pathlib import Path
import json
from sympy import factorint,integer_nthroot
from functools import lru_cache

@lru_cache(None)
def kernel(n):
    a=b=1
    for p,e in factorint(n).items():
        if e%3==1:a*=p
        if e%3==2:b*=p
    return a,b

def build(limit=400):
    classes={}
    for m in range(2,limit+1):
        for n in range(1,m):
            if (m+n)%2==0 or gcd(m,n)>1:continue
            vals=[m,n,m-n,m+n,m*m+n*n]
            k=2
            for v in vals:
                a,b=kernel(v);k*=a*b*b
            if k%8==0:k//=8
            if gcd(k,2*3*7*31*67*79*139*223)>1:continue
            P=2*m*n*(m**4-n**4)
            ratio,ok=integer_nthroot(P//k,3)
            assert P==k*ratio**3 and ok
            classes.setdefault(k,(m,n,ratio))
    return classes

if __name__=='__main__':
    d=Path(__file__).resolve().parent
    cls=build()
    out=[]
    for k in sorted(cls)[:300]:
        m,n,r=cls[k]
        for height in range(32000,264001,8000):
            t=int(integer_nthroot(height**3//k,3)[0])+1
            while gcd(t,2*3*7*31*67*79*139*223)!=1:t+=1
            H=k*t**3
            if H>325000**3:continue
            out.append((H,k,m,n,r,t))
    out=sorted(set(out))
    (d/'cases.txt').write_text(''.join(' '.join(map(str,x))+'\n' for x in out))
    print('triangle classes',len(cls),'selected heights',len(out),'unique H',len({x[0] for x in out}), 'max H',max(x[0] for x in out))
