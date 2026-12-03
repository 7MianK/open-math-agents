"""Exact rank-two lattice enumeration of the sole remaining linked-sum curve."""
from math import gcd, prod
from itertools import product
import argparse,json,time
from pathlib import Path
from sympy import nthroot_mod,integer_nthroot,isprime
ROOT=Path(__file__).resolve().parent
S=2451910157011021615957946;D=2438846590886845507798417;f=4853
fs=((2,1),(37,1),(1409,1),(1663681,1),(14134868843801,1))
fd=((13,1),(17,2),(29,2),(61,1),(277,1),(7537,1),(6060928669,1))

def crt_roots(scalar,M,factors):
    assert all(isprime(p) and p<2**64 for p,k in factors) and prod(p**k for p,k in factors)==M
    roots=[0];mod=1
    for p,k in factors:
        q=p**k;rr=[int(z) for z in nthroot_mod(scalar,6,q,all_roots=True)]
        assert len(rr)==gcd(6,(p-1)*p**(k-1)) and len(set(rr))==len(rr) and all(pow(t,6,q)==scalar%q for t in rr)
        inv=pow(mod,-1,q);roots=[v+mod*((r-v)*inv%q) for v,r in product(roots,rr)];mod*=q
    assert len(roots)==len(set(roots)) and all(pow(t,6,M)==scalar%M for t in roots)
    return sorted(roots)

def reduced(c,M,W):
    a=(M,0);b=(c,W)
    def norm(u):return u[0]**2+u[1]**2
    while True:
        if norm(b)<norm(a):a,b=b,a
        dot=a[0]*b[0]+a[1]*b[1];q=(2*dot+norm(a))//(2*norm(a))
        if q==0:break
        b=b[0]-q*a[0],b[1]-q*a[1]
    det=a[0]*b[1]-a[1]*b[0]
    if det<0:b=-b[0],-b[1]
    assert a[0]*b[1]-b[0]*a[1]==M*W
    return a,b

def intersect(A,B,lo,hi):
    if A>0:return -( (B-lo)//A ), (hi-B)//A
    if A<0:return -( (hi-B)//(-A) ), (B-lo)//(-A)
    return ((-10**100,10**100) if lo<=B<=hi else (1,0))

def recover(z,v):
    t,r=divmod(z**6-D*v**6,S)
    if t<=0 or r:return None
    u,ok=integer_nthroot(t,6)
    return int(u) if ok and gcd(int(u),v,z)==1 else None

def data():
    W=int(integer_nthroot(D,6)[0]);assert W**6<=D<(W+1)**6
    roots=crt_roots(D,S,fs);assert len(roots)==144
    return W,roots

def run(B):
    W,roots=data(); vs=[(p,{S*pow(i,6,p)%p for i in range(p)}) for p in [7,13,19,31,43,61,73]]
    counters=[0,0,0,0];hits=[];start=time.monotonic()
    for c in roots:
        (x,y),(t,w)=reduced(c,S,W);det=S*W
        maxk=(abs(x)+abs(y))*B//det
        for k in range(-maxk,maxk+1):
            a,b=intersect(x,k*t,1,B);aa,bb=intersect(y,k*w,W,B);lo=max(a,aa);hi=min(b,bb)
            for j in range(lo,hi+1):
                z=j*x+k*t;v=(j*y+k*w)//W;counters[0]+=1
                if gcd(z,v)>1 or gcd(v,S)>1:continue
                counters[1]+=1
                if not all((pow(z,6,p)-D*pow(v,6,p))%p in rs for p,rs in vs):continue
                counters[2]+=1
                u=recover(z,v);counters[3]+=1
                if u:hits.append((z,u,v))
    out=dict(bound=B,weighted_base=W,roots=len(roots),counters=counters,hits=hits,seconds=round(time.monotonic()-start,3));print(out)
    (ROOT/f'height-{B}.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('bound',type=int);run(p.parse_args().bound)
