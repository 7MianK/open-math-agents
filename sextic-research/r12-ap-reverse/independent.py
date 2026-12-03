"""Re-enumerate target triples by 2/3/7 CRT and validate residuals, roots and figures."""
from collections import Counter
from functools import cache
from math import gcd,prod
from split_ap import ROOT,H,gp
import json
from sympy import primerange
def crt(a,m,b,n):return a+m*((b-a)*pow(m,-1,n)%n)
def family(roles):
    rs=[0];m=1
    for p,role in zip([2,3,7],roles):
        if role:q=p**6;ts=[a for a in range(1,q) if pow(a,6,q)==1]
        else:q=p;ts=[0]
        rs=[crt(r,m,t,q) for r in rs for t in ts];m*=q
    return m,rs
def val(n,p):
    e=0
    while n%p==0:n//=p;e+=1
    return e,n
def masks():
    ret=[]
    for p0 in primerange(2,314):
        p=int(p0);m=8 if p==2 else 9 if p==3 else p
        sixth={pow(v,6,m) for v in range(1,m) if v%p}
        mod=m*p if p<=3 else p
        directions=[(a,1) for a in range(mod)]+[(1,b) for b in range(0,mod,p)]
        pairs=[val(H(a,b),p) for a,b in directions]
        if p>3 and any(e for e,u in pairs):continue
        ret.append((p,m,{(e%6,(u*i)%m) for e,u in pairs for i in sixth}))
    return ret
def inspect():
    branches=[(family([p2==1,p3==1,1]),family([p2==2,p3==2,0]))
              for p2 in (0,1,2) for p3 in (1,2)]
    loc=masks()
    stored={tuple(map(int,l.split())) for l in (ROOT/'targets.txt').read_text().splitlines()}
    log=Counter();nkeep=0;perms=Counter()
    power=[i**6 for i in range(100001)]
    for f in range(2,100001):
        if gcd(f,42)!=1:continue
        for (ma,ra),(mb,rb) in branches:
            for a0 in ra:
                a0=a0*f%ma or ma
                for a in range(a0,f,ma):
                    gap=power[f]-power[a]
                    for b0 in rb:
                        b0=b0*f%mb or mb
                        for b in range(b0,f,mb):
                            if power[b]>=gap:break
                            if gcd(gcd(f,a),b)!=1:continue
                            odd=not ((a|b)&1)
                            log[odd]+=1
                            d=gap-power[b];assert d%21**6==0
                            R=d//21**6
                            for p,m,ss in loc:
                                e,u=val(R,p)
                                if (e%6,u%m) not in ss:break
                            else:
                                assert (f,a,b,R) in stored
                                nkeep+=1;perms[odd]+=1
    assert nkeep==len(stored)==22123
    assert sorted(log.values())==[204439,1003675]
    return [dict(total=v,odd=k,kept=perms[k]) for k,v in log.items()]
def verify_theorem():
    rows=[json.loads(l) for l in (ROOT/'progressions.jsonl').read_text().splitlines()]
    ex={p for r in rows if 'excluded' in r for p,e in [r['excluded']]}
    giv=gp('h=2*x^6+30*x^4+30*x^2+3;\n'+''.join(f'print([isprime({p}),poldegree(gcd(h*Mod(1,{p}),lift(Mod(x*Mod(1,{p}),h)^{p})-x))]);\n' for p in sorted(ex)))
    results={p:deg for p,(prime,deg) in zip(sorted(ex),giv) if prime==1};assert set(results)==ex
    for r in rows:
        if 'excluded' in r:
            p,e=r['excluded'];n=r['N'];assert n%p**e==0 and n%p**(e+1)!=0
            if results[p]:assert e>1 and p<500 and not any(H(j,1)%(p**e)==0 for j in range(p**e))
    points=[json.loads(l) for l in (ROOT/'points.jsonl').read_text().splitlines()]
    assert len([p for p in points if p['FAB'] and p['zero']])==15
    assert (ROOT/'lattice-hit.txt').read_text().splitlines()==['-1 15473 6321405508 43','-1 6321378522 12642768557 43']
    return dict(projective_obstructions=sum('excluded' in r for r in rows),distinct_obstructing_primes=len(ex),split_targets=len(rows)-sum('excluded' in r for r in rows),certified_quotient_zero=15)
if __name__=='__main__':
    a=inspect();b=verify_theorem()
    print(json.dumps(dict(branch_counts=a,certificates=b),indent=2))
