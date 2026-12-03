"""Independent replay of the rational exceptional-summand exclusions; run with gp on PATH or GP set."""
import functools,itertools,math,json,os,subprocess
from pathlib import Path
from sympy import primerange
base=Path(__file__).resolve().parent.parent
read=lambda name:json.loads((base/name).read_text())
rows=read('initial.json')
allrecords={r:list(zip(ps,es)) for r,ps,es in map(json.loads,(base/'factors.jsonl').read_text().splitlines())}
primes=sorted({p for f in allrecords.values() for p,v in f})
gp=os.environ.get('GP','gp')
gp_input='p=['+','.join(map(str,primes))+']; print([#p,vecmin(vector(#p,i,isprime(p[i]))),vecmax(vector(#p,i,logint(p[i],2)+1))]);\n'
result=subprocess.run([gp,'-q','-f'],input=gp_input,text=True,check=True,capture_output=True)
assert not result.stderr and result.stdout.strip().startswith(f'[{len(primes)}, 1,')
print('PARI proven prime count, least Boolean result, largest bit length:',result.stdout.strip())
assert all(math.prod(p**v for p,v in f)==r and all(v>0 for p,v in f) and len(set(p for p,v in f))==len(f) for r,f in allrecords.items())

def ratios(p,H):
    aa=[(a,pow(a,6,p**6)) for a in range(1,H) if math.gcd(a,42)==42//p]
    ans=[]
    for b in range(1,H+1):
        if math.gcd(b,42)>1:continue
        target=pow(b,6,p**6)
        for a,s in aa:
            if a>=b:break
            if s==target and math.gcd(a,b)==1:ans.append((a,b))
    return ans

sets=[ratios(p,H) for p,H in zip((2,3,7),rows['heights'])]
print('rational heights and sizes:',rows['heights'],list(map(len,sets)))
def sixths(m):return {n**6%m for n in range(m)}
def binary(m):
    S=sixths(m);return {(a+b)%m for a in S for b in S}
univ=[64,256,729,343,49,81]+[p for p in primerange(3,400) if p%4==3]
filters=sorted([(m,binary(m)) for m in univ],key=lambda t:len(t[1])/t[0])
def vp(t,p):
    i=0
    while t%p==0:t//=p;i+=1
    return i
cur=set()
n=positive=modok=0
bad=[p for p in primerange(2,3000) if p%4==3]
for parts in itertools.product(*sets):
    n+=1
    D=math.lcm(*(b for a,b in parts))
    A=tuple((D//b)*a for a,b in parts)
    v=D**6-sum(w**6 for w in A)
    if v<=0:continue
    positive+=1
    r,rem=divmod(v,42**6);assert rem==0
    if not all(r%m in ok for m,ok in filters):continue
    modok+=1
    if any(r%p==0 and vp(r,p)%6 for p in bad):continue
    cur.add((D,A,r))
assert cur=={(t['D'],tuple(t['A']),t['r']) for t in rows['all_scales']}
assert {r for D,A,r in cur}==set(allrecords)
print('all triples, positive residual, universal congruences, after valuations:',n,positive,modok,len(cur),flush=True)

# Use prime exponents differently: send a subset of p=1 mod12 factors
# to the quartic B_2, and the remaining factors to B_1.
def assignments(f):
    keep=[(p,p**(v%6)) for p,v in f if v%6]
    if any(p%4==3 for p,w in keep):return set()
    q=math.prod(w for p,w in keep)
    split=[w for p,w in keep if p%12==1]
    return {(q//b,b) for mask in itertools.chain.from_iterable(itertools.combinations(split,k) for k in range(len(split)+1))
            for b in [math.prod(mask)]}
live={r:assignments(f) for r,f in allrecords.items()}
tests=[64,81,125,49,169,19,31,37,43,61,73,97,103,109,127,139,151,157,163,181,193,199,343,243,256,961]
@functools.cache
def bits(residues):return sum(1<<v for v in residues)
for m in tests:
    p=next(i for i in range(2,m+1) if m%i==0)
    possible=[set() for _ in range(m)]
    squares={(i*i%m,bool(i%p)) for i in range(m)}
    for a,xunit in squares:
        for b,yunit in squares:
            if xunit or yunit:possible[(a+b)%m].add((a*a-a*b+b*b)%m)
    possible=[bits(tuple(sorted(c))) for c in possible]
    images={a:tuple(sorted({a*s%m for s in sixths(m)})) for a in range(m)}
    cache={}
    def ok(a,b):
        key=a%m,b%m
        if key not in cache:
            mask=bits(images[key[1]])
            cache[key]=any(possible[v]&mask for v in images[key[0]])
        return cache[key]
    live={r:{(a,b) for a,b in vals if ok(a,b)} for r,vals in live.items()}
live={r:v for r,v in live.items() if v}
assert live=={int(r):{tuple(a) for a in v} for r,v in read('all-scales-result.json')['survivors'].items()}
print('residuals after factor local tests:',len(live))

def non_squares_elliptic(r,a,b):
    if math.isqrt(b)**2!=b:return True
    # Equal numerator bases forces r/2 to be a rational sixth power.
    factors=dict(allrecords[r])
    assert any((factors.get(p,0)-(p==2))%6!=0 for p in {2,*factors})
    return False

def ramified(r,a,b):
    for p,v in allrecords[r]:
        if p<=3:continue
        if a%p==0:
            # Independent Jacobi from sympy, no root extraction.
            from sympy.functions.combinatorial.numbers import legendre_symbol
            if legendre_symbol(3*b,p)!=1:return False
        if b%p==0:
            # Check BOTH possible z=(u/v)^2, whose quadratic residues coincide.
            from sympy.ntheory import sqrt_mod
            for root in sqrt_mod(-3,p,all_roots=True):
                z=(root+1)*pow(2,-1,p)%p
                assert (z*z-z+1)%p==0 and pow(z,(p-1)//2,p)==1
                if pow(a*(z+1),(p-1)//2,p)!=1:return False
    return True
live={r:{(a,b) for a,b in v if non_squares_elliptic(r,a,b) and ramified(r,a,b)} for r,v in live.items()}
live={r:v for r,v in live.items() if v}
assert live=={int(r):{tuple(a) for a in v} for r,v in read('ramified-result.json').items()}
print('rationals remaining',[(D,A,r) for D,A,r in sorted(cur) if r in live])
print('excluded triples',n-sum(r in live for D,A,r in cur),'of',n)
