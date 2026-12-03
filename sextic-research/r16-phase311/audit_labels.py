"""Independent norm factorizations, class assignments, and modular discriminant checks."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd,prod
from pathlib import Path
import json,subprocess,sys
from sympy import factorint,primerange

D=Path(__file__).resolve().parent
prime_cache=set()
@cache
def fac(n):
    fs={int(p):int(e) for p,e in factorint(n).items()}
    assert 0<n<2**64 and prod(p**e for p,e in fs.items())==n
    prime_cache.update(fs)
    return fs
@cache
def roots(p):
    return {x*x%p:x for x in range(p)}

def mask_at(f,c,p,k):
    roots_p=roots(p);n=(f*f+c*c)%p; ks=k%p
    ret={int(ks not in roots_p)} if p%4==1 and n in roots_p else set()
    for a in roots_p: # a is one squared coordinate
        u=(n-a)%p
        if not u:continue
        delta=((n+a)**2-4*ks*pow(u,-1,p))%p
        if delta not in roots_p:continue
        diff=roots_p[delta]
        v=((n+a+diff)*((p+1)//2))%p;t=(n+a-v)%p
        if (n-v)%p in roots_p and (n-t)%p in roots_p:
            assert u*v*t%p==ks
            ret.add(sum(q not in roots_p for q in (u,v,t)))
    return ret

def triples(hard):
    ps=sorted(p for p in hard if p%4==1)
    k=prod(p for p,e in hard.items() if e%2)
    ls=[prod(t) for size in range(len(ps)+1) for t in combinations(ps,size)]
    ls=sorted(d for d in ls if d%8==1 and d%3==1 and d%7 in (1,2,4))
    L=set(ls);out=[]
    for i,a in enumerate(ls):
        for b in ls[i:]:
            x=a*b//gcd(a,b)**2
            z=x*k//gcd(x,k)**2
            if z>=b and z in L:out.append((a,b,z))
    return out

def verify(gp):
    src=[tuple(map(int,row.split())) for row in (D/'finite-100000.txt').read_text().splitlines()]
    expect=[tuple(map(int,row.split())) for row in (D/'refined-100000.txt').read_text().splitlines()]
    seen=[];prime_list=list(primerange(5,401));rows=(D/'classes-100000.jsonl').open()
    total=alive=0;sol=[]
    for f,c in src:
        x=fac(f*f+f*c+c*c); y=fac(f*f-f*c+c*c)
        if any(p%4==3 and e%2 for row in [x,y] for p,e in row.items()):continue
        seen.append((f,c));ff,cc,initial,stop,late=json.loads(next(rows))
        assert (ff,cc)==(f,c)
        K=Counter(x)+Counter(y)+Counter(fac(c))+Counter(fac(c));k=prod(p**e for p,e in K.items())
        assert k==c*c*(f**4+f*f*c*c+c**4)
        rr=triples(K);assert initial==len(rr);total+=initial
        for p in prime_list:
            if k%p==0:continue
            possible=mask_at(f,c,p,k)
            squares=roots(p)
            rr=[r for r in rr if sum(d%p not in squares for d in r) in possible]
            if not rr:
                assert stop==p;break
        assert rr==list(map(tuple,late));alive+=len(rr)
        if rr:sol.append((f,c,rr))
    assert seen==expect and next(rows,None) is None
    if gp:
        # Independent unconditional proofs for all prime values used in the norm and class factorizations.
        values=sorted(prime_cache)
        script='\n'.join(f'if(!isprime({p}),error("composite"));' for p in values)+'\nprint("PRIMES OK");\n'
        run=subprocess.run([gp,'-fq'],input=script,capture_output=True,text=True,check=True)
        assert not run.stderr and run.stdout.strip()=='PRIMES OK'
    print('finite',len(src),'norm-admissible',len(seen),'prime factors certified',len(prime_cache),'initial class triples',total,'surviving triples',alive)
    print('surviving slopes',sol)
    f,c=97795,48216;n=f*f+c*c
    assert n%421==0 and n%421**2 and all(pow(-d,210,421)==420 for d in (7173360961,16603928401))
    print('terminal conic obstructions at 421 verified')
if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else None)
