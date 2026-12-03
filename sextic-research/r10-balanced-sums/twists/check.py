"""Exact arithmetic for the infinite s=1 family; uses PARI for primality and finite-field roots."""
import argparse
from fractions import Fraction
from itertools import count
from math import gcd, prod, isqrt
from pathlib import Path
import json, subprocess
from sympy import isprime

HERE=Path(__file__).resolve().parent
N0=208046977573376723867948053995139524954
A,B=3012957,143061184
FACTORS=(2,3,19,4133,2901853,152165341780302253658069989)
BRANCH_ROOTS={4133:1038,2901853:476521,152165341780302253658069989:452135815643312752011135}

def primes(n):
    return [p for p in range(2,n+1) if all(p%i for i in range(2,isqrt(p)+1))]
def numerator(t):
    return 1+t**6+(1+t)**6
def derivative(t):
    return 6*(t**5+(t+1)**5)
def local_seed():
    # At a unit prime an exact unit sixth-power residue suffices. A simple root also suffices.
    for p in primes(400):
        if p in (2,3):
            modulus={2:8,3:9}[p]
            assert N0%p==0 and (N0//p)%p
            assert any(numerator(t)%p==0 and numerator(t)//p*pow(N0//p,-1,modulus)%modulus==1
                       for t in range(p*modulus))
            continue
        roots=any(numerator(t)%p==0 and derivative(t)%p for t in range(p))
        if N0%p==0:assert roots;continue
        powers={pow(t,6,p) for t in range(1,p)}
        assert roots or any(numerator(t)*pow(N0,-1,p)%p in powers for t in range(p))
    for p,t in BRANCH_ROOTS.items():
        assert numerator(t)%p==0 and derivative(t)%p
def modulus():
    # Conditions on 2,3,11 include the conductor 132 of the cubic's sign character.
    m=a=1
    for p in sorted(set(primes(400))|set(FACTORS)):
        q=8 if p==2 else 9 if p==3 else p
        target=-1 if p in (3,11) else 1
        a+=m*((target-a)*pow(m,-1,q)%q);m*=q
    return a,m
def verify_samples(gp,search):
    a,m=modulus()
    assert m%132==0 and a%8==1 and a%9==8 and a%11==10 and gcd(a,m)==1
    # Check by reciprocity: (-4/l)(-3/l)(-11/l) = 1 * (-1) * (-1).
    assert (a%4,a%3,pow(a,5,11))==(1,2,10)
    sample_file=HERE/'sample-primes.json'
    if search:
        cand=[]
        for j in count():
            p=a+j*m
            if isprime(p):cand.append([j,p])
            if len(cand)==28:break
    else:cand=json.loads(sample_file.read_text())
    test='g=1+x^6+(1+x)^6;\n'
    test+=''.join(f'print([{j},isprime({p}),#polrootsmod(g,{p})]);\n' for j,p in cand)
    run=subprocess.run([gp,'-fq','-s','128M'],input=test,text=True,capture_output=True,check=True)
    assert not run.stderr,run.stderr
    info=[json.loads(s) for s in run.stdout.splitlines()]
    assert len(info)==len(cand)
    selected=[]
    for (j,p),(jj,prime,nroots) in zip(cand,info):
        assert j==jj and p==a+j*m and prime
        if nroots==6:selected.append([j,p])
        elif not search:raise AssertionError((j,nroots))
    if search:
        assert len(selected)>=2
        selected=selected[:2]
        sample_file.write_text(json.dumps(selected,indent=2)+'\n')
    assert len(selected)==2
    print('CRT modulus has',len(str(m)),'decimal digits; checked prime example indices',[p[0] for p in selected])
    print('example digit lengths',[len(str(p)) for _,p in selected])
def check_f8():
    def mul(a,b):
        c=0
        while b:
            if b&1:c^=a
            b>>=1;a<<=1
            if a&8:a^=11
        return c
    def power(x,e):
        y=1
        for _ in range(e):y=mul(y,x)
        return y
    def tr(x):return x^power(x,2)^power(x,4)
    xs=[x for x in range(1,8) if tr(x)==0]
    assert len(xs)==3 and all(tr(power(x,6))==1 for x in xs)
def checks(gp,search):
    assert N0*42**6==(A+B)**6-A**6-B**6 and prod(FACTORS)==N0 and N0%19**2!=0
    check_f8();local_seed()
    run=subprocess.run([gp,'-fq','-s','256M',str(HERE/'seed.gp')],capture_output=True,text=True,check=True)
    assert not run.stderr,run.stderr
    expected='[1, 1, 1, 1, -1188, 1]'
    assert run.stdout.strip()==expected,run.stdout
    print('base factorization squarefree; primitive seed and local tests passed')
    print('PARI exact rank bounds 1,1; torsion order 1; cubic class and unit certificate passed')
    verify_samples(gp,search)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--gp',default='gp');ap.add_argument('--find-samples',action='store_true')
    args=ap.parse_args();checks(args.gp,args.find_samples)
