from functools import lru_cache
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import json,sys
from sympy import sqrt_mod, integer_nthroot
here=Path(__file__).resolve().parent
def mult(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def power(a,n):
    y=(1,0)
    while n:
        if n%2:y=mult(y,a)
        a=mult(a,a);n//=2
    return y
@lru_cache(None)
def corn(p):
    if p==2:return (1,1)
    assert p%4==1
    r=int(sqrt_mod(-1,p));a,b=p,min(r,p-r)
    while b*b>p:a,b=b,a%b
    c=isqrt(p-b*b);assert b*b+c*c==p
    return (b,c)
def reps(fac):
    v=[(1,0)]
    for p,e in fac:
        a,b=power(corn(p),e);choices=[(a,b)] if p==2 else [(a,b),(a,-b)]
        v=[mult(w,s) for w in v for s in choices]
    return v
def main(B):
    rows=json.loads((here/'gaussian.json').read_text())
    bases=[reps(fac) for u,v,fac,n,R in rows];small=list(range(B+1))
    for i in range(2,isqrt(B)+1):
        if small[i]==i:
            for j in range(i*i,B+1,i):
                if small[j]==j:small[j]=i
    mod=7*13*19
    cub={pow(i,3,mod) for i in range(mod)}
    counts=[0]*len(rows);tested=[0]*len(rows);md=0
    norms=[]
    for m in range(1,B+1,2):
        mm=m;f=[]
        while mm>1:
            q=small[mm]
            if q%4!=1:break
            e=0
            while mm%q==0:e+=1;mm//=q
            f.append((q,6*e))
        if mm>1:continue
        md+=1
        for z in reps(f):
            for i,row in enumerate(rows):
                for base in bases[i]:
                    A,C=mult(base,z);counts[i]+=1
                    if A%mod not in cub or C%mod not in cub:continue
                    tested[i]+=1
                    x,s=integer_nthroot(abs(A),3);y,t=integer_nthroot(abs(C),3)
                    if s and t and x*y and gcd(gcd(x,y),m)==1:
                        assert x**6+y**6==row[3]*m**6
                        print('WITNESS',i,m,x,y,flush=True)
    print('denominator bound',B,'admissible denominators',md,'Gaussian allocations',counts,'cube tests',tested)
if __name__=='__main__':main(int(sys.argv[1]))
