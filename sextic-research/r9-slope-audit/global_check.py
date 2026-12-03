"""Validate the complete positive sieve box, every rejection and each local point certificate."""
from fractions import Fraction as F
from pathlib import Path
from math import gcd
from collections import Counter
from functools import cache
from sympy import factorint,isprime,primerange
import json,sys
from box_tables import allowed,N
HERE=Path(__file__).resolve().parent;SOURCE=HERE.parent/'r9-slope-map'

def local_val(q,p):
    q=F(q);v=0
    while q.numerator%p==0:q/=p;v+=1
    while q.denominator%p==0:q*=p;v-=1
    return v,q

def res(q,m):return q.numerator*pow(q.denominator,-1,m)%m

def nth(q,p,k):
    if not q:return True
    v,u=local_val(q,p)
    if v%k:return False
    if p==2:return k%2!=0 or res(u,8)==1
    if p==3 and k in (3,6):return res(u,9) in ([1,8] if k==3 else [1])
    return pow(res(u,p),(p-1)//gcd(k,p-1),p)==1

def ramified(a,b,p):
    if not b%p:return nth(-1,p,6)
    t=res(F(a,b),p);D=(-t*t-2)%p
    if D==0:return nth(t*pow(2,-1,p)%p,p,3)
    if pow(D,(p-1)//2,p)!=1:return False
    if p%3==2:return True
    # Check both roots are cubes or zero *without* extracting either root. The polynomial
    # X(X^((p-1)/3)-1) vanishes in F_p[X]/(X²-tX+(t²+1)/2) exactly in this case.
    c=(t*t+1)*pow(2,-1,p)%p
    def mul(z,w):
        x,y=z;u,v=w;return ((x*u-c*y*v)%p,(x*v+y*u+t*y*v)%p)
    n=(p-1)//3+1;ans=(1,0);base=(0,1)
    while n:
        if n%2:ans=mul(ans,base)
        base=mul(base,base);n//=2
    return ans==(0,1)

def check_negative(a,b,r,n):
    tag,p=r;assert isprime(p);D=F(n,2)
    if tag=='ramified':return local_val(n,p)[0]%6 and not ramified(a,b,p)
    if tag=='good':
        fin,inf=allowed(p,p,n)
        return res(F(a,b),p) not in fin if b%p else 0 not in inf
    val,k,kroot={'den':(b,3,6),'sum':(a*a+b*b,3,3),'disc':(a*a+2*b*b,2,2)}[tag]
    return 6*n%p and local_val(val,p)[0]%k and not nth(D,p,kroot)

def check_cert(n,a,b,p,w):
    # section is a projective point with (x,y,z)=(1,-1,0).
    t=F(a,b);tag=w[0]
    if tag=='section':return nth(F(2,n),p,6)
    if tag=='x':
        x=F(w[1],w[2]);y3=t-x**3;w6=(1+x**6+y3*y3)/n;return nth(y3,p,3) and nth(w6,p,6)
    if tag=='simple':
        if p<=3 or b%p==0:return False
        u=w[1];v=(res(t,p)-u)%p
        # Lift both variables together with z=w=1 by the invertible x,y Jacobian.
        return (u*u+v*v+1-n)%p==0 and p>3 and u%p and v%p and (u-v)%p and nth(u,p,3) and nth(v,p,3)
    if tag=='at-w-zero':
        z,u=w[1:];s=t*z**3;v=(res(s,p)-u)%p
        # U,V below are the two actual cube values when w=0; unit cube roots exist once
        # the lifted discriminant gives the two assigned residue roots (in either order).
        return p>3 and u%p and v%p and (u*u+v*v+z**6)%p==0 and nth(-s*s-2*z**6,p,2) and nth(u,p,3) and nth(v,p,3)
    raise ValueError(tag)

def controls():
    mods=[(2,128),(3,243),(7,49)]+[(p,p) for p in primerange(5,120) if p!=7]
    for x,y,z in [(1,2,3),(2,9,11),(18,27,35),(81,49,47),(3,11,27)]:
        t=F(x**3+y**3,z**3);a,b=t.numerator,t.denominator;n=x**6+y**6+z**6
        for p,m in mods:
            fin,inf=allowed(p,m,n);assert (res(t,m) in fin if b%p else res(1/t,m) in inf)
        for p,e in factorint(n).items():
            if p>3 and e%6:assert ramified(a,b,p)
        for k,tag in [(b,'den'),(a*a+b*b,'sum'),(a*a+2*b*b,'disc')]:
            for p in factorint(k):
                if (6*n)%p:assert not check_negative(a,b,(tag,p),n)
        for p in [2,3,7,13,19,29]:assert check_cert(n,a,b,p,['x',x,z])
    print('Five independent nonzero rational controls pass all three sieve stages.')

def run():
    wild=HERE.parent/'r9-slope-wild';rows=[json.loads(s) for s in (SOURCE/'first-1m.jsonl').read_text().splitlines()];box=[tuple(map(int,s.split())) for s in Path(sys.argv[1]).read_text().splitlines()]
    assert len(box)==len(set(box))==len(rows)==2562 and set(box)=={(a,b) for a,b,_ in rows}
    for a,b,r in rows:
        if r:assert check_negative(a,b,r,N),(a,b,r)
    print('Complete box survivors:',len(box),'rejected for a verified reason:',sum(bool(r) for _,_,r in rows))
    ex_wild={tuple((w['a'],w['b'])) for s in (wild/'certificates.jsonl').read_text().splitlines() for w in [json.loads(s)] if all(isinstance(local,dict) for local in w['local'].values())}
    seen=set();counter=Counter();M=0
    for path in SOURCE.glob('everywhere-*.json'):
        d=json.loads(path.read_text());assert d['N']==N;a,b=d['a'],d['b'];assert gcd(a,b)==1 and (a,b) not in seen;seen.add((a,b))
        # Characteristic zero and all p outside these primes have a smooth (3,6) intersection.
        bad=set(primerange(2,8465))|set(factorint(6*N*a*b*(a*a+b*b)*(a*a+2*b*b)))
        ps=[w[0] for w in d['primes']];assert len(ps)==len(set(ps)) and set(ps)==bad
        for p,*w in d['primes']:
            assert isprime(p) and check_cert(N,a,b,p,w),(a,b,p,w)
            counter[w[0]]+=1;M=max(M,p)
    assert seen==ex_wild and len(seen)==20;print('Complete local data:',len(seen),dict(sorted(counter.items())),'largest finite prime:',M)
    controls()
if __name__=='__main__':run()
