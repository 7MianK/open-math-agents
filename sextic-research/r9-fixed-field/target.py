from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from collections import Counter
import json,math,subprocess
from sympy import kronecker_symbol, primerange
pdir=Path(__file__).parent
seeds=[json.loads(r) for r in (pdir.parent/'ternary-brauer-r8/factors.jsonl').read_text().splitlines()]
gp='/tmp/sextic-pari/usr/bin/gp'
def norm(indices,d):
    ans=[]
    for i in indices:
        n,ps,es=seeds[i];f=dict(zip(ps,es));f[2]=f.get(2,0)+1
        if all(e%2==0 or kronecker_symbol(-d if d%4==3 else -4*d,q)!=-1 for q,e in f.items()):
            ans.append(i)
    return ans
def gp_run(code):
    out=subprocess.run([gp,'-fq'],input='\n'.join(code+['quit','']),capture_output=True,text=True)
    assert not out.stderr,out.stderr
    return list(map(json.loads,out.stdout.strip().splitlines()))
@lru_cache(None)
def squares(m):return {i*i%m for i in range(m)}
@lru_cache(None)
def sixths(m):return {pow(i,6,m) for i in range(m)}
def test(d,a,b,n,p,m):
    coeff=32*n
    while coeff%(p**6)==0:coeff//=p**6
    rhs={coeff*z%m for z in sixths(m)}
    sq=squares(m)
    def dot(c,h):
        A=a*h%m;B=b*h%m
        aa=A*A%m;cc=c*c%m
        P=((aa+cc)*(aa*aa+14*aa*cc+cc*cc)+32*pow(B,6,m))%m
        if P not in rhs:return False
        K=((a*(aa+3*cc))**2+32*b**6*h**4)*d%m
        return K in sq
    return any(dot(c,1) for c in range(m)) or any(dot(1,h) for h in range(0,m,p))
def potential(sources):
    eligible={}
    for key,row in enumerate(sources):
        d,a,b,*_=row
        for i in norm(range(len(seeds)),d):
            eligible[key,i]=True
    print('initial',len(eligible))
    stages=[(2,2**10),(3,3**6),(7,7**2),(13,13),(19,19),(31,31),(37,37),(43,43),(61,61),(73,73),(97,97)]
    for p,m in stages:
        eligible={key:val for key,val in eligible.items() if test(*sources[key[0]][:3],seeds[key[1]][0],p,m)}
        print(m,len(eligible),end='; ')
    print()
    codes=['ok(p,a,b)=#polrootsmod((a^2+x^2)*(a^4+14*a^2*x^2+x^4)+32*b^6,p)>0;']
    for (k,i) in eligible:
        d,a,b,*_=sources[k];n,ps,es=seeds[i]
        good=[p for p,e in zip(ps,es) if p>3 and e%6]
        codes.append(f'if(prod(j=1,{len(good)},ok({good}[j],{a},{b})),print([{k},{i}]));')
    passed=gp_run(codes)
    print('after primes dividing N:',len(passed),[(sources[k][:3],i) for k,i in passed][:2])
    for p in primerange(5,151):
        passed=[(k,i) for k,i in passed if test(*sources[k][:3],seeds[i][0],p,p)]
    return passed
def simple():
    result=[]
    for line in (pdir/'triples-400.txt').read_text().splitlines():
        d,x,y,z,k=map(int,line.split())
        s=Fraction(x+y,z)
        result.append((d,s.numerator,s.denominator,x,y,z,k))
    return result
if __name__=='__main__':
    raw=simple()
    live=potential(raw)
    print([(raw[k],i) for k,i in live])
