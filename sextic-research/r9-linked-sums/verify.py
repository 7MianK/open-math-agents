"""Independently replay all-height local certificates, positive controls and lattice bounds."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
import json
from sympy import integer_nthroot
from linked import identities,primes,locate
from height import S,D,fs,fd,crt_roots,reduced,intersect
from wheel import scan,windows,MODS
ROOT=Path(__file__).resolve().parent
EXTRA=((1,132,133),(71,92,147))

@cache
def weights(p):
    m={2:8,3:9}.get(p,p);units={pow(i,6,m) for i in range(m) if i%p};return m,units|{0},units

def direct(coeffs,p):
    # Enumerate the minimum valuation class, and evaluate coefficients
    # using all and nonzero unit powers separately, not a normalized chart.
    m,full,unit=weights(p);pairs=[]
    for c in coeffs:
        v=0
        while c%p==0:v+=1;c//=p
        pairs.append((v%6,c%m))
    for j in range(3):
        e=pairs[j][0];sets=[]
        for idx,(k,a) in enumerate(pairs):
            mult=a*pow(p,(k-e)%6,m)
            sets.append({mult*x%m for x in (unit if idx==j else full)})
        if {(x+y)%m for x,y in product(sets[0],sets[1])}&{(-z)%m for z in sets[2]}:return True
    return False

def trial_prime(p):return p>=2 and all(p%q for q in range(2,isqrt(p)+1))

def run():
    ref=identities();assert len(ref)==546 and EXTRA not in ref
    rows=[];hist=Counter();casehist=[Counter(),Counter()];cold=[]
    for idx,(a,b) in enumerate(ref+[EXTRA]):
        s=sum(x**6 for x in a);assert s==sum(x**6 for x in b)
        for side,other in ((a,b),(b,a)):
            for f in side:
                d=s-f**6;co=[s,d,-1];p=next((p for p in primes(400) if not locate(co,p)),None)
                if p:
                    assert not direct(co,p);reason='local'
                else:
                    assert all(direct(co,p) for p in primes(400))
                    p=next((p for p in [2399,2556523,3391,4240200919] if s%p==0 and s%(p*p)!=0),None)
                    if p:
                        assert p%4==3 and trial_prime(p);reason='binary valuation'
                    else:
                        reason='locally soluble';cold.append((s,d,f,side,other))
                hist[reason]+=1;casehist[int(idx==len(ref))][reason]+=1
                rows.append([idx+1,f,reason,p])
    assert hist=={'local':3276,'binary valuation':4,'locally soluble':2} and len(rows)==3282
    assert set(c[2] for c in cold)=={1,4853}
    fact={S:(fs,fd),10824753654794:(((2,1),(397,1),(1237,1),(11021173,1)),((13,1),(37,1),(73,1),(308283361,1)))}
    for s,d,f,side,other in cold:
        assert gcd(s,d)==1 and gcd(f,s*d)==1
        for z,fac in zip((s,d),fact[s]):
            assert prod(p**k for p,k in fac)==z and all(trial_prime(p) and 0<k<6 for p,k in fac)
        assert all(p==2 or p%4==1 for p,k in fact[s][0])
    # Planted mixed p-adic valuations, including primes 2 and 3.
    for x,y,z in [(1,1,3),(2,9,7),(8,81,25),(11,12,49),(1,14,9)]:
        for a,b in [(1,1),(2,11),(17,36),(365,364)]:
            cs=[z**6*a,z**6*b,-a*x**6-b*y**6]
            assert all(locate(cs,p) and direct(cs,p) for p in primes(79))
    # A known genuine nonintegral plane-sextic point with S-D=1^6.
    s,d=365,364;f=1;roots=crt_roots(d,s,((5,1),(73,1)))
    count,hits=scan(300,s,d,f,roots)
    brute=[]
    for z in range(1,301):
        for v in range(1,z+1):
            t,r=divmod(z**6-d*v**6,s)
            if r or t<=0:continue
            u,ok=integer_nthroot(t,6)
            if ok and gcd(z,v,int(u))==1:brute.append([z,int(u),v])
    assert sorted(hits)==sorted(brute) and [3,1,1] in hits
    # Check candidate word membership directly for positive and negative
    # coefficients, both prime-power and homogeneous prime shortcuts.
    for m in MODS:
        a,b,c,e=13,-17,-23,37;x,y=365,364;rs={x*pow(i,6,m)%m for i in range(m)}
        w=windows(m,a,b,c,e,x,y,3*m+5)
        for k in [-m,-1,0,1,2,m+3]:
            for lo in [-m-2,0,2*m+1]:
                bits=w[k%m]>>(lo%m)
                for n in range(2*m+2):
                    u=(a*(lo+n)+c*k)%m;v=(b*(lo+n)+e*k)%m
                    good=gcd(u,v,m)==1 and (pow(u,6,m)-y*pow(v,6,m))%m in rs
                    assert bool(bits&(1<<n))==good
    # Three good reductions independently certify trivial rational torsion
    # on the supplemental Mordell quotient. For every ell omit p=ell.
    c=(10824753654794-1)**3*10824753654794**2
    orders={p:1+sum((y*y-x**3-c)%p==0 for x,y in product(range(p),repeat=2)) for p in (7,61,79)}
    assert orders=={7:3,61:76,79:97} and all(gcd(*(n for q,n in orders.items() if q!=p))==1 for p in orders)
    # Witnesses to each final nonpower decision in the large lattice search.
    h=json.loads((ROOT/'wheel-10000000000000000000.json').read_text());assert len(h['exact_checks_Z_V_floorU'])==h['exact_roots_tested']==3
    for z,v,u in h['exact_checks_Z_V_floorU']:
        m,r=divmod(z**6-D*v**6,S)
        assert r==0 and 0<z<=10**19 and gcd(z,v)==1 and u**6<m<(u+1)**6
    (ROOT/'local-certificates.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
    out=dict(main_catalogue_cases=3276,main=dict(casehist[0]),supplemental_cases=6,supplemental=dict(casehist[1]),
             excluded_before_elliptic_descent=3280,globally_excluded_after_supplemental_rank_check=3281,locally_soluble=cold,controls=20,planted_rational_point='(U/Z,V/Z)=(1/3,1/3) on 365 X^6+364 Y^6=1',
             source_sha256=sha256((ROOT/'source.csv').read_bytes()).hexdigest())
    (ROOT/'audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out))
if __name__=='__main__':run()
