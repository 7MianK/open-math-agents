"""Recheck full ideal supports and all finite character comparisons without PARI."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations,product
from math import gcd,prod
from pathlib import Path
import json
from sympy import integer_nthroot,isprime,sqrt_mod
HERE=Path(__file__).resolve().parent
S=2451910157011021615957946
D=2438846590886845507798417
RAM=(2,37,1409,1663681,14134868843801)
PS=(13,17,29,61,277,7537,6060928669)
ES=(1,2,2,1,1,1,1)

def decompose(a,p):
    assert a
    k=0
    while a%p==0:
        a//=p;k+=1
    return k,a

def remcube(a,primes):
    a=abs(a)
    for p in primes:
        _,a=decompose(a,p)
    return integer_nthroot(a,3)[1]

def roots(s,p):
    rr=list(map(int,sqrt_mod(s,p,all_roots=True)))
    assert len(rr)==2 and all((r*r-s)%p==0 for r in rr)
    return rr

def unit_power(a,s,p,r):
    """At sqrt(s)=r mod p, return the valuation and leading unit of A+B sqrt(s)."""
    A,B=a
    norm=A*A-s*B*B
    vn,_=decompose(norm,p)
    mod=p
    while mod<=p**vn:
        nxt=mod*mod
        r=(r-(r*r-s)*pow(2*r,-1,nxt))%nxt
        assert (r*r-s)%nxt==0
        mod=nxt
    u=(A+B*r)%mod
    v,k=decompose(u,p)
    assert v<=vn
    return v,k%p

def ideal_support(p,a,s,ram):
    A,B=a
    content=gcd(A,B)
    c=A//content;e=B//content
    primes=set(ram)|({p} if p!=1 else set())
    assert remcube(content,primes)
    assert remcube(c*c-s*e*e,primes)
    for q in ram:
        assert decompose(A*A-s*B*B,q)[0]%3==0
    if p!=1:
        e=[unit_power(a,s,p,r)[0]%3 for r in roots(s,p)]
        assert sorted(e)==[0,1]
        return e
    return []

def code(u,p):
    power=(p-1)//3
    assert (p-1)%3==0 and u%p
    omega=next(pow(j,power,p) for j in range(2,p) if pow(j,power,p)!=1)
    return (1,omega,pow(omega,2,p)).index(pow(u,power,p))

def local_patterns(s,d,q):
    rr=roots(s,q)
    vals=set()
    if d%q:
        sixth={pow(t,6,q)for t in range(q)}
        for z in range(q):
            if (pow(z,6,q)-s)*pow(d,-1,q)%q not in sixth:continue
            residues=[(z**3+t)%q for t in rr]
            pair=[[code(y,q)] if y else range(3) for y in residues]
            vals.update(product(*pair))
        if d%q in sixth:vals.add((0,0))
    else:
        # v_q(d) is 1 or 2 in all inputs. The chart parameter is a unit.
        assert decompose(d,q)[0] in (1,2)
        vals={tuple(code(2*t,q) for t in rr)}
    return vals

def mask(s,d,basis,classes,q):
    rr=roots(s,q)
    patterns=local_patterns(s,d,q)
    geo=[[unit_power(c,s,q,r) for c in basis] for r in rr]
    chars=[[code(u,q) for v,u in row]for row in geo]
    good=set()
    for i,c in enumerate(classes):
        sym=tuple(sum(k*z for k,z in zip(c,cc))%3 for cc in chars)
        v=[sum(k*e for k,(e,_)in zip(c,row))%3 for row in geo]
        if d%q:
            assert v==[0,0]
            if sym in patterns:good.add(i)
        else:
            assert sorted(v)==[0,decompose(d,q)[0]]
            targets=next(iter(patterns))
            if all(ex or sym[j]==targets[j] for j,ex in enumerate(v)):good.add(i)
    return good

def make_cases(ps,es,rows):
    pairs=[uu for p in ps for uu in [rows[p],(rows[p][0],-rows[p][1])]]
    classes=[]
    for choices in product((0,1),repeat=len(ps)):
        e=[v for i,j in zip(es,choices) for v in ((i,0) if j==0 else (0,i))]
        classes.extend(e+[c] for c in range(3))
    return pairs+[rows[1]],classes

def run():
    assert prod(RAM)==S and S%4==2 and prod(p**e for p,e in zip(PS,ES))==D
    assert all(isprime(p) for p in RAM+PS) and gcd(S,D)==1
    inp=[json.loads(line)for line in (HERE/'representatives.jsonl').read_text().splitlines()]
    rows={p:(a,b) for p,a,b in inp}
    for p,a in rows.items():ideal_support(p,a,S,RAM)
    vs=[unit_power(rows[1],S,61,t)for t in roots(S,61)]
    assert all(v%3==0 for v,u in vs) and any(code(u,61)for v,u in vs)
    basis,classes=make_cases(PS,ES,rows)
    assert len(classes)==384
    masks={q:mask(S,D,basis,classes,q) for q in (7,19,31,271,13,61)}
    pool=set(range(len(classes)))
    for q,m in masks.items():
        pool&=m
        print(q,'patterns',sorted(local_patterns(S,D,q)),'survivors',len(pool))
    assert not pool
    print('smallest obstructing prime sets')
    for k in range(1,7):
        mins=[cc for cc in combinations(masks,k) if not set.intersection(*(masks[q]for q in cc))]
        if mins:print(mins);break
    compact=set(range(len(classes)))
    for q in (31,277,6060928669):
        compact&=mask(S,D,basis,classes,q)
        print('three-prime proof',q,'remaining',len(compact))
    assert not compact
    return masks

if __name__=='__main__':run()
