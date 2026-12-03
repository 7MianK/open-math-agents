"""Known positive sextic points. Identify the occurring class by exact arithmetic in Q(sqrt(2))."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from sympy import factorint,primerange
from verify import make_cases,mask,roots,ideal_support,local_patterns

def times(z,t):
    a,b=z;c,d=t
    return a*c+2*b*d,a*d+b*c
def inverse(z):
    a,b=z;n=a*a-2*b*b
    return F(a,n),F(-b,n)
def power(z,e):
    if e<0:return power(inverse(z),-e)
    v=(1,0)
    while e:
        if e&1:v=times(v,z)
        z=times(z,z);e//=2
    return v

def generator(p):
    for b in range(1,50000):
        for n in (2*b*b+p,2*b*b-p):
            if n>=0 and isqrt(n)**2==n:return isqrt(n),b
    raise ValueError(p)

def run(k,m):
    d=k**6-2*m**6
    fac=factorint(d);ps=tuple(map(int,fac));es=tuple(fac.values())
    rows={p:generator(p)for p in ps};rows[1]=(1,1)
    assert all(e in (1,2)for e in es)
    for p,a in rows.items():ideal_support(p,a,2,(2,))
    basis,cases=make_cases(ps,es,rows)
    alpha=(k**3,m**3)
    matches=set()
    cubes={power((1,1),3*j)for j in range(-50,51)}
    cubes|={(-a,-b)for a,b in cubes}
    for i,v in enumerate(cases):
        z=(1,0)
        for u,e in zip(basis,v):z=times(z,power(u,e))
        if times(alpha,inverse(z)) in cubes:matches.add(i)
    assert len(matches)==1
    tested=[]
    for q in [*primerange(7,120),*ps]:
        if q in tested or q%3!=1 or pow(2,(q-1)//2,q)!=1:continue
        tested.append(q)
        assert matches<=mask(2,d,basis,cases,q),(k,m,q)
    if m==7:
        assert (0,0) in local_patterns(2,d,7)
    print('r=',F(k,m),'t=',F(1,m),'D=',d,'support',fac,'retained exact class',sorted(matches),'tested',tested)
if __name__=='__main__':
    for k,m in ((3,1),(5,3),(19,7),(51,2)):run(k,m)
