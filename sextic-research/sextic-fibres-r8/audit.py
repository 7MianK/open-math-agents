"""Independent projective chart and valuation-class tests, coverage checks and prime certification."""
import argparse
import functools
import itertools
import json
import math
import subprocess
import sys
from pathlib import Path
from sympy import factorint,integer_nthroot,primerange

ROOT=Path(__file__).parent.resolve()
sys.path.insert(0,str(ROOT.parent/'linear-seeds'))
from search import integer_representations
from reconstruct import controls as reconstruction_controls

PRIMES=[int(p) for p in primerange(5,401)]
prime_set=set()
@functools.cache
def factors(n):
    r={int(k):int(v) for k,v in factorint(n).items()}
    assert math.prod(p**e for p,e in r.items())==n
    prime_set.update(r)
    return r

@functools.cache
def residues(m):
    return frozenset(pow(x,6,m) for x in range(m))

@functools.cache
def charts(m,unit_coefficients):
    coeffs=list(unit_coefficients)
    V=residues(m)
    for i in range(3):
        a,b,c=coeffs[i],coeffs[(i+1)%3],coeffs[(i+2)%3]
        left={(a+b*x)%m for x in V}
        if any((-c*y)%m in left for y in V):return True
    return False

@functools.cache
def good_character(p,h,n):
    if pow((-h)%p,(p-1)//math.gcd(6,p-1),p)==1:return True
    V=residues(p)
    return any((n-h*x)%p in V for x in V)

def check_modular(n,h):
    nf,hf=factors(n),factors(h)
    for p in set(nf)|set(hf):
        if p<=3:continue
        v,w=nf.get(p,0),hf.get(p,0)
        triples=[(0,1),(w%6,h//p**w),(v%6,-n//p**v)]
        classes=[[c%p for i,c in triples if i==j] for j in range(6)]
        largest=max(classes,key=len)
        if len(largest)==3:continue
        if len(largest)<2:return False
        a,b=largest
        if pow(-a*pow(b,-1,p)%p,(p-1)//math.gcd(6,p-1),p)!=1:return False
    for p,m in [(2,64),(3,81),(2,512),(3,729)]:
        v,w=nf.get(p,0),hf.get(p,0)
        c=(1,h//p**(w-w%6)%m,(-n//p**(v-v%6))%m)
        if not charts(m,c):return False
    for p in PRIMES:
        if p%6!=1:continue
        v,w=nf.get(p,0),hf.get(p,0)
        if v%6 or w%6:continue
        if not good_character(p,(h//p**w)%p,(n//p**v)%p):return False
    return True

def ratio_audit(filename,rows):
    data=json.loads((ROOT/filename).read_text());cap=data['cap']
    result=[]
    # Reverse both loops and test the repeated valuation class directly.
    for b in range(1,cap+1):
        for a in range(1,b+1):
            if math.gcd(a,b)>1:continue
            h=a**6+b**6
            for f,A,B,n in rows:
                if check_modular(n,h):result.append((f,n,a,b,h))
    assert set(result)==set(map(tuple,data['survivors']))
    return [sum(data['counts'].values()),len(result)]

def strip(n,p):
    v=0
    while n%p==0:v+=1;n//=p
    return v,n

@functools.cache
def normalized_pairs(p):
    m={2:64,3:81}.get(p,p)
    units={pow(x,6,m) for x in range(m) if x%p}
    return m,{(x+y)%m for x in units for y in residues(m)}

def binary(n,p):
    v,u=strip(n,p);m,V=normalized_pairs(p)
    return u*p**(v%6)%m in V

def coordinate_audit():
    j=json.loads((ROOT/'coordinate-13.json').read_text());n=j['n']
    expected={(r['h'],r['q']):r for r in j['locally_soluble']}
    bad={(h,q):(p,v) for h,q,p,v in j['bad_primes']}
    counts=[0,0,0,0]
    for q in reversed(range(1,17)):
        if math.gcd(q,2*3*7)>1:continue
        for h in range(1,int(integer_nthroot(n*q**6-1,6)[0])+1):
            if math.gcd(h,q)>1:continue
            counts[0]+=1
            R=n*q**6-h**6
            if any(not binary(R,p) for p in (2,3,7)):continue
            counts[1]+=1
            if any(not binary(R,p) for p in PRIMES if p>7 and p%4==3):continue
            counts[2]+=1
            if (h,q) in bad:
                p,v=bad.pop((h,q));prime_set.add(p)
                assert p%4==3 and p>400 and strip(R,p)[0]==v and v%6
            else:
                row=expected.pop((h,q));fact=factors(R)
                assert fact=={int(p):v for p,v in row['factors'].items()}
                assert all(v%6==0 for p,v in fact.items() if p%4==3 and p>400)
                counts[3]+=1
    assert not expected and not bad and counts==j['counts']
    return counts

def planted():
    controls_count=0
    for a,b in itertools.combinations_with_replacement(range(1,8),2):
        if math.gcd(a,b)!=1:continue
        for r,s in [(1,1),(3,5),(8,15)]:
            h=a**6+b**6;n=r**6+h*s**6
            assert check_modular(n,h)
            controls_count+=1
    assert check_modular(164634914,5**6+44**6)
    n=164634914;q=5;r=n*q**6-117**6
    assert [5,44] in integer_representations(r,factors(r))
    return controls_count+1

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--gp',default='gp');args=parser.parse_args()
    rows=json.loads((ROOT.parent/'two-linear'/'five-million.json').read_text())['rows']
    allrows=ratio_audit('ratios-all.json',rows)
    first=ratio_audit('ratios-first.json',rows[:1])
    co=coordinate_audit();positive=planted()
    pp=sorted(prime_set)
    p=subprocess.run([args.gp,'-fq','-s','96M'],input='print(vecmin(apply(isprime,'+str(pp)+')))\n',text=True,capture_output=True,check=True)
    assert p.stdout.strip()=='1',(p.stdout,p.stderr)
    print(json.dumps(dict(unconditional_prime_checks=len(pp),fixed_coordinate_counts=co,ratio_sweeps=[allrows,first],
                          positive_ratio_controls=positive,
                          reconstruction_checks=reconstruction_controls()['modular_checks']),indent=2))
