"""Generate triangle fibres using 7^3 on a leg and all anisotropic odd primes."""
from pathlib import Path
from math import gcd
from functools import cache
from sympy import integer_nthroot,primerange
from generate import kernel
import json

def unit(n,p):
    v=0
    while n%p==0:n//=p;v+=1
    return n,v

def classes(bound=18000):
    primes=[int(p) for p in primerange(5,401)]
    ternary={}
    anis=[]
    for p in primes:
        s={pow(i,6,p) for i in range(p)}
        two={(u+v)%p for u in s for v in s}
        ternary[p]={(v+w)%p for v in two for w in s}
        if (p-1) not in two:anis.append(p)
    assert anis==[7,31,67,79,139,223]
    out={}
    total=0
    for m in range(2,bound+1):
        if m%7==0 and m%343!=0:continue
        if m%3==0 and m%27!=0:continue
        if m%2==0 and unit(m,2)[1]%3!=2:continue
        # Each of the two nonsplit primes must divide one of m,n,m-n,m+n at least cubically.
        if m%343:
            ns=(n for a in sorted({0,m%343,(-m)%343}) for n in range(a or 343,m,343))
        elif m%27:
            ns=(n for a in sorted({0,m%27,(-m)%27}) for n in range(a or 27,m,27))
        else:ns=range(1,m)
        for n in ns:
            if (m+n)%2!=1 or gcd(m,n)>1:continue
            if m%27 and n%27 not in (0,m%27,(-m)%27):continue
            P=2*m*n*(m**4-n**4)
            if unit(P,2)[1]%3 or unit(P,3)[1]%3:continue
            total+=1
            for p in anis:
                u,v=unit(P,p)
                if v%3 or (3*u*u)%p not in ternary[p]:break
            else:
                k=2
                for w in (m,n,m-n,m+n,m*m+n*n):
                    a,b=kernel(w);k*=a*b*b
                if k%8==0:k//=8
                r,exact=integer_nthroot(P//k,3);assert exact and k*r**3==P
                if k>325000**3 or k in out:continue
                must=1
                for p in primes:
                    if (3*k*k)%p not in ternary[p]:must*=p
                if k*must**3<=325000**3:out[k]=(m,n,r,must)
    print('ramified triangle candidates',total,'admissible cube classes',len(out),flush=True)
    return out

if __name__=='__main__':
    out=classes()
    cases=set()
    for k,(m,n,r,must) in out.items():
        for h in range(31000,321001,5000):
            t=int(integer_nthroot(h**3//(k*must**3),3)[0])+1
            while gcd(t,2*3*7*31*67*79*139*223)>1:t+=1
            scale=must*t
            H=k*scale**3
            if H<=325000**3:cases.add((H,k,m,n,r,scale))
    dest=Path(__file__).resolve().parent
    (dest/'admissible.txt').write_text(''.join(' '.join(map(str,z))+'\n' for z in sorted(cases)))
    print('sampled target heights',len(cases))
