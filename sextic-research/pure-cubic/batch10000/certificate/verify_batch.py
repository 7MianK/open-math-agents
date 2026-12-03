"""Independent replay of the supplied prime routes. All elementary arithmetic is local."""
from itertools import product
import json
from pathlib import Path
from functools import cache
from finite_split_base import update, evaluate

ROOT=Path(__file__).parent
GENERATORS=[[-1,1,0],[81,0,0],[-4,1,0]]
def read(name):return [json.loads(z) for z in (ROOT/name).read_text().splitlines()]

def sqrt_prime(n,p):
    n%=p
    if n==0:return 0
    assert pow(n,(p-1)//2,p)==1
    q=p-1;s=0
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)==1:z+=1
    c=pow(z,q,p);t=pow(n,q,p);r=pow(n,(q+1)//2,p)
    while t!=1:
        i=0;v=t
        while v!=1:v=v*v%p;i+=1
        b=pow(c,1<<(s-i-1),p)
        r=r*b%p;t=t*b*b%p;c=b*b%p;s=i
    assert r*r%p==n
    return r

def normsplit(p,root,G,live):
    zeta=(sqrt_prime(-3,p)-1)*pow(2,-1,p)%p
    roots=[root*zeta%p,root*zeta*zeta%p]
    assert len(set([*roots,root]))==3 and all(pow(z,3,p)==65%p for z in roots)
    def chi(z):return pow(z%p,(p-1)//6,p)
    t=1
    while chi(t*t)==1:t+=1
    scalars=[1,chi(t*t),chi(t**4)]
    targets={tuple(m*chi(z-root)%p for z in roots) for m in scalars}
    values=[[evaluate(f,z,p) for z in roots] for f in G]
    assert all(all(row) for row in values)
    out=[]
    for T in live:
        coords=[]
        for j in (0,1):
            v=values[0][j]
            for i,e in enumerate(T,1):v=v*pow(values[i][j],e,p)%p
            coords.append(chi(v))
        if tuple(coords) in targets:out.append(T)
    return out

def mixed(p,N,root,G,live):
    q=pow(65,pow(3,-1,p-1),p)
    assert pow(q,3,p)==65%p
    # Quadratic factor has power basis h, with h²=-qh-q².
    def mul(x,y):
        a,b=x;c,d=y
        return ((a*c-b*d*q*q)%p,(a*d+b*c-b*d*q)%p)
    def power(z,n):
        r=(1,0)
        while n:
            if n%2:r=mul(r,z)
            z=mul(z,z);n//=2
        return r
    def char(x,y):return (pow(x%p,(p-1)//2,p),power(y,(p*p-1)//6))
    if root is not None:
        assert q==root
        targets={char(0,(-q,1))}
    else:
        six={pow(i,6,p) for i in range(p)};targets=set()
        for u,v in product(range(p),repeat=2):
            if u==v==0 or (pow(u,6,p)+65*pow(v,6,p))*pow(N,-1,p)%p not in six:continue
            targets.add(char(u*u+v*v*q,(u*u,v*v)))
    gen=[char(evaluate((a,b,c),q,p),((a-c*q*q)%p,(b-c*q)%p)) for a,b,c in G]
    assert all(b!=(0,0) for a,b in gen)
    out=[]
    for T in live:
        a,b=gen[0]
        for e,(v,w) in zip(T,gen[1:]):
            a=a*pow(v,e,p)%p;b=mul(b,power(w,e))
        if (a,b) in targets or (0,b) in targets:out.append(T)
    return out

def wild3(delta,live,N,m):
    def mul(x,y):
        c=[0]*5
        for i in range(3):
            for j in range(3):c[i+j]+=x[i]*y[j]
        return ((c[0]+65*c[3])%m,(c[1]+65*c[4])%m,c[2]%m)
    def power(x,n):
        y=(1,0,0)
        for _ in range(n):y=mul(x,y)
        return y
    alpha={(u*u%m,v*v%m,0) for u,v,t in product(range(m),repeat=3)
           if (u%3 or v%3) and (u**6+65*v**6-N*t**6)%m==0}
    # Mod 9 forces v divisible by 3. Enforce this also in the preliminary mod 3 test.
    alpha={a for a in alpha if a[1]%3==0}
    units={power(x,6) for x in product(range(m),repeat=3) if (x[0]-x[1]+x[2])%3}
    gen=[(-1,1,0),power((22,1,1),2),(-4,1,0)]
    return [T for T in live if any(mul(mul(mul(mul(delta,power(gen[0],T[0])),
                    power(gen[1],T[1])),power(gen[2],T[2])),w) in alpha for w in units)]

def main():
    seeds=read('seeds.jsonl');reps=read('twists.jsonl');routes=read('routes.jsonl')
    assert len(seeds)==len(reps)==len(routes)==1196
    count=0;good=0;terminal=[]
    for (F,A,raw,N,fac,_),(f,a,n,allocs),(ff,aa,route) in zip(seeds,reps,routes):
        assert (F,A,N)==(f,a,n) and (F,A)==(ff,aa) and len(route)==len(allocs)
        primes=[p for p,e in fac]
        for (roots,delta),places in zip(allocs,route):
            count+=1
            live=list(product(range(6),range(3),range(6)))
            G=[delta,*GENERATORS]
            for p in places:
                r=roots[primes.index(p)] if p in primes else None
                if p%3==2:live=mixed(p,N,r,G,live)
                elif r is not None:live=normsplit(p,r,G,live)
                else:live=update(65,N,p,primes,roots,G,live)
            if live:
                terminal.append((F,A))
                assert (F,A) in [(299, 84), (6121, 1764), (9229, 378), (9439, 1890)] and len(live)==9
                for m,expected in [(3,3),(9,0)]:
                    live=wild3(delta,live,N,m)
                    print("local modulus",m,"remaining",len(live))
                    assert len(live)==expected
            assert not live
        good+=1
    assert sorted(terminal)==[(299, 84), (6121, 1764), (9229, 378), (9439, 1890)]
    print("unramified survivors",terminal)
    print("verified endpoints, ideal allocations, initial sixth-power classes",good,count,108*count)
    print("global survivors",0)
if __name__=="__main__":main()
