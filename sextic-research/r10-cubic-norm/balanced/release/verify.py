"""Replay the cubic ideal and simultaneous local checks for the symmetric sextic."""
import argparse
import json
import subprocess
from collections import defaultdict
from itertools import product
from math import prod, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def field_data(row, gp):
    prime_factors = row['factors']
    primes = [p for p, e in prime_factors]
    n = prod(p**e for p, e in prime_factors)
    given = row.get('control', [])
    if given:
        a, b = given
        assert n == 42**6 * (a**6 + b**6 + (a+b)**6)
    else:
        a, b = row['A'], row['B']
        assert n == (a+b)**6 - a**6 - b**6
    assert primes == sorted(set(primes)) and all(e > 0 for p,e in prime_factors)
    prefix = (f'f=x^3+15*x^2+15*x+33; C={32*n}; pvals={primes}; given={given};'
              'aa=1; bb=1; d=1;\n')
    job = subprocess.run([gp, '-fq', '-s', '160M'], cwd=HERE,
                         input=prefix+(HERE/'field.gp').read_text(),
                         text=True, capture_output=True, check=True)
    assert not job.stderr, job.stderr
    data = defaultdict(list)
    for line in job.stdout.splitlines():
        tag, *fields = json.loads(line)
        data[tag].append(fields)
    assert len(data['meta']) == len(data['three']) == len(data['seven']) == 1
    assert len(data['joint']) >= 10 and data['ramified']
    assert len(data['true']) == (3 if given else 0)
    assert data['meta'][0][:3] == [-1188, 16, []]
    return n, data



def sixth_form(t):
    return t**6 + (t+1)**6 + 1


def valuation(n,p):
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v,n


def source_local_points(n, factors, data):
    large = {p for p,e in factors if p>400 and e%6}
    assert {p for p,r in data['large_root']} == large
    for p,r in data['large_root']:
        assert sixth_form(r)%p==0 and (r**5+(r+1)**5)%p
    # At 2 and 3 the unit sixth-power subgroups have conductor 8 and 9.
    for p,modulus,depth in ((2,8,64),(3,9,81)):
        v,u = valuation(n,p)
        def unit_witness(t):
            w,r = valuation(sixth_form(t),p)
            return (w-v)%6==0 and (r-u)%modulus==0
        assert any(unit_witness(t) for t in range(depth))
    for p in range(5,401):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):
            continue
        v,u = valuation(n,p)
        sixth = {u*pow(t,6,p)%p for t in range(1,p)}
        assert any((sixth_form(t)%p==0 and (t**5+(t+1)**5)%p)
                   or (v%6==0 and sixth_form(t)%p in sixth) for t in range(p))


def initial_states(places, exponents):
    blocks = []
    primes = sorted(set(p for p, e, f, r in places))
    for p in primes:
        subset = [place for place in places if place[0] == p]
        v = exponents[p] % 3
        if p == 2:
            blocks.append([w for w in product(range(3),repeat=len(subset))
                           if sum(e*place[2] for e,place in zip(w,subset))%3 == v])
        elif v:
            blocks.append([tuple(v if j == k else 0 for k in range(len(subset)))
                           for j,place in enumerate(subset) if place[2] == 1])
        else:
            blocks.append([(0,)*len(subset)])
    return [sum(items, ())+(e,) for items in product(*blocks) for e in range(3)]


def single_conditions(data, row):
    places = data['meta'][0][3]
    exponents = dict(row['factors'])
    exponents[2] += 5
    states = initial_states(places,exponents)
    for position, matrix in data['support']:
        states = [s for s in states if not s[position-1] or any(
            all((dot(s,v)-scalar*g-c)%3 == 0 for g,c,v in matrix)
            for scalar in range(3))]
    plane_count = len(states)
    for tag in ('three','seven'):
        basis, _, wanted = data[tag][0]
        allowed = set(map(tuple,wanted))
        states = [s for s in states if tuple(dot(s,column)%3 for column in zip(*basis)) in allowed]
    for prime, roots, _, pole, _, entries in data['good']:
        def possible(s):
            for h in range(3):
                logs = [(dot(s,vector)-h*g)%3 for g,vector,values in entries]
                if pole and not any(logs):
                    return True
                if any(all(values[j] == -1 or values[j] == log
                           for log,(_,_,values) in zip(logs,entries)) for j in range(len(roots))):
                    return True
            return False
        states = [s for s in states if possible(s)]
    return states, plane_count


def joint_good(triples, states, row):
    p, target_valuations, basis, local_points = row
    logs = [tuple(dot(s,coeff)%3 for g,r,four,coeff in basis) for s in states]
    keep = set()
    for point in local_points:
        for scalar in range(3):
            matches = []
            for pos, expected in enumerate(point):
                matches.append([j for j,log in enumerate(logs) if all(
                    v == -1 or (w-v-scalar*g+(four if pos==0 else 0))%3 == 0
                    for w,v,(g,r,four,coeff) in zip(log,expected,basis))])
            for i,j,k in product(*matches):
                if all((u+v+w-r)%3 == 0 for u,v,w,(_,r,_,_) in zip(logs[i],logs[j],logs[k],basis)):
                    keep.add((i,min(j,k),max(j,k)))
    return triples & keep


def joint_ramified(triples, states, row):
    p, exponent, basis, local_points = row
    def compatible(indices, point, scalar):
        for pos,(index,component) in enumerate(zip(indices,point)):
            for value,(ideal,g,four,coeff) in zip(component,basis):
                s = states[index]
                if s[ideal] != (exponent if value == -1 else 0):
                    return False
                if value != -1 and (dot(s,coeff)-value-scalar*g+(four if pos==0 else 0))%3:
                    return False
        return True
    return {(i,j,k) for i,j,k in triples if any(
        compatible(indices,point,scalar) for indices in ((i,j,k),(i,k,j))
        for point in local_points for scalar in range(3))}


def verify(row,gp):
    n,data=field_data(row,gp)
    source_local_points(n,row['factors'],data)
    states,plane=single_conditions(data,row)
    target=data['joint'][0][1]
    assert all(v[1]==target for v in data['joint'])
    triples={(i,j,k) for i,si in enumerate(states) for j,sj in enumerate(states)
             for k in range(j,len(states)) if all(
                 (a+b+c-w)%3==0 for a,b,c,w in zip(si,sj,states[k],target))}
    stages=[['one image',len(states)],['ideal product',len(triples)]]
    triples={t for t in triples if states[t[0]][:2]==(0,0)
             and states[t[1]][:2]==states[t[2]][:2]==(2,1)}
    if len(triples)!=stages[-1][1]:
        stages.append([2,len(triples)])
    for label, local_test in [('joint',joint_good),('ramified',joint_ramified)]:
        for rec in data[label]:
            if not triples:
                break
            triples=local_test(triples,states,rec)
            if len(triples)!=stages[-1][1]:
                stages.append([rec[0],len(triples)])
    if 'control' in row:
        ids=[states.index(tuple(vector)) for pos,vector in sorted(data['true'])]
        assert (ids[0],min(ids[1:]),max(ids[1:])) in triples
    else:
        assert not triples, (row,triples)
    return [row.get('control') or [row['A'],row['B']], plane, stages]


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--gp',default='gp')
    args=parser.parse_args()
    for row in json.loads((HERE/'cases.json').read_text()):
        print(json.dumps(verify(row,args.gp)),flush=True)
