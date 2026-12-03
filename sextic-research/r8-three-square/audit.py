#!/usr/bin/env python3
"""Audit saved certificates by following individual points, with no search-code imports."""
from functools import cache
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from subprocess import run
from shutil import which
import argparse
import json

HERE = Path(__file__).resolve().parent

def read(name):
    return json.loads((HERE/name).read_text())

def small_prime(p):
    return p >= 2 and all(p % d for d in range(2,isqrt(p)+1))

@cache
def cubes(p):
    assert small_prime(p)
    return {i**3 % p for i in range(p)}

@cache
def orbit(seed, q, p):
    """Iterate the vector form of quaternion conjugation until the point returns."""
    a,b,c,d = q
    norm = sum(s*s for s in q)
    inv = pow(norm,-1,p)
    scale = 2*a*a - norm
    x,y,z = seed
    good = []
    for k in range(2*p+3):
        if x in cubes(p) and y in cubes(p) and z in cubes(p):
            good.append(k)
        dot = 2*(b*x+c*y+d*z)
        x,y,z = ((scale*x + dot*b + 2*a*(c*z-d*y))*inv%p,
                 (scale*y + dot*c + 2*a*(d*x-b*z))*inv%p,
                 (scale*z + dot*d + 2*a*(b*y-c*x))*inv%p)
        if (x,y,z) == seed:
            return k+1, tuple(good)
    raise AssertionError('point orbit exceeded safe period bound')

def verify(point,q,cert):
    assert 'bound' not in cert
    period, valid = 1, {0}
    for p in cert['primes']:
        r,ok = orbit(tuple(x%p for x in point),tuple(x%p for x in q),p)
        goal = lcm(period,r)
        ok = set(ok)
        valid = {i for v in valid for i in range(v,goal,period) if i%r in ok}
        period = goal
    assert not valid and cert['period'] % period == 0

def prove_prime_factors(rows, gp):
    primes=sorted({int(p) for row in rows for p in row['fac']})
    program=('ps='+str(primes)+';\nif(vecmin(apply(isprime,ps))==1,'
             'print("proved ",#ps),print("composite"));\n')
    out=run([gp,'-q','-f'],input=program,text=True,capture_output=True,check=True)
    assert not out.stderr and out.stdout.strip() == f'proved {len(primes)}',out
    return len(primes)

def audit(gp):
    sources=read('basepoints.json')
    parent=json.loads((HERE.parent/'two-linear'/'five-million.json').read_text())['rows']
    assert len(sources) == len(parent) == 437
    for row,(f,a,b,n) in zip(sources,parent):
        assert [f,a,b,n] == [row[s] for s in ('F','A','B','N')]
        assert f == a+b and f**6 == a**6+b**6+42**6*n
        assert sum(x*x for x in row['P']) == n
    orbits=read('orbits.json')
    Q=orbits['quaternions']
    assert len(Q) == 24
    certs=orbits['certificates']
    assert {(i,j) for i,j,_ in certs} == {(i,j) for i in range(437) for j in range(24)}
    for i,j,cert in certs:
        verify(sources[i]['P'],Q[j],cert)
    fibres=read('circles.json')
    prime_count=prove_prime_factors(fibres,gp)
    lookup={}
    count=0
    for row in fibres:
        i,t=row['i'],row['t']
        m=sources[i]['N']-t**6
        fac={int(p):e for p,e in row['fac'].items()}
        assert all(e>0 and (p%4 != 3 or not e%2) for p,e in fac.items())
        assert prod(p**e for p,e in fac.items()) == m
        reps=row['reps']
        assert len(set(map(tuple,reps))) == len(reps)
        assert all(0<=u<=v and u*u+v*v == m for u,v in reps)
        # Jacobi's r_2(M) count checks the completeness of the integral list independently.
        r2 = 4*prod(e+1 for p,e in fac.items() if p%4 == 1)
        assert sum(4 if u==0 or u==v else 8 for u,v in reps) == r2
        assert i not in lookup
        lookup[i]=[(t**3,u,v) for u,v in reps]
        count+=len(reps)
    cover = [13,37,229]
    covered = [sum(any(u%p not in cubes(p) or v%p not in cubes(p) for p in cover[:i])
                   for seeds in lookup.values() for _,u,v in seeds) for i in range(1,4)]
    assert covered[-1] == count
    examples = [(54377,44,229),(224041,200,429)]
    for ell,a,b in examples:
        assert small_prime(ell) and ell == a*a+b*b and a*b*(a*a-b*b)%prod(cover) == 0
    primes=[p for p in range(5,1001,4) if small_prime(p)]
    split={}
    for p in primes:
        a,b=next((a,isqrt(p-a*a)) for a in range(1,isqrt(p//2)+1)
                 if isqrt(p-a*a)**2 == p-a*a)
        split[p]=(a,b,0,0)
    circle=read('circle-orbits.json')
    assert len(circle) == count*len(primes)
    seen=set()
    for i,j,ell,cert in circle:
        verify(lookup[i][j],split[ell],cert)
        seen.add((i,j,ell))
    assert len(seen)==len(circle)
    return dict(sphere_points=len(sources),rotation_orbits=len(certs),circle_fibres=len(fibres),
                proven_prime_factors=prime_count,integral_circle_seeds=count,
                split_primes=len(primes),circle_orbits=len(circle),all_certificates_passed=True,
                arbitrary_support_cover=cover,cumulative_covered_seeds=covered,
                arbitrary_support_prime_examples=examples)

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp',default=which('gp') or '/tmp/sextic-pari/usr/bin/gp')
    args=parser.parse_args()
    result=audit(args.gp)
    (HERE/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
