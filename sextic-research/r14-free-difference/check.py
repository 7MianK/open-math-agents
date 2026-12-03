"""Independent brute-force tests and actual positive controls."""
import hashlib
import itertools
import json
from math import gcd
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from io import StringIO
from differences import factors_sieve, roots, triangle, iroot, run

ROOT=Path(__file__).resolve().parent


def independent_matches(exe):
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'input'
        H=11
        quads={sum(a**6 for a in row):row for row in itertools.combinations_with_replacement(range(1,H+1),4)}
        rng=random.Random(1414)
        probes=set(quads)|{rng.randrange(4*H**6)+1 for _ in range(4000)}
        f.write_text(''.join(f'{n} 0 0 0\n' for n in sorted(probes)))
        rs=subprocess.check_output([exe,str(H),str(f)],text=True).splitlines()
        seen={}
        for l in rs:
            if not l.startswith('HIT '):continue
            _,n,u,v,d,*xs=l.split()
            n=int(n);xs=list(map(int,xs))
            assert len(xs)==4 and all(1<=x<=H for x in xs) and sum(x**6 for x in xs)==n
            seen[n]=xs
        assert seen.keys()==quads.keys()
        return dict(inputs=len(probes),genuine_positives=len(seen),genuine_negatives=len(probes)-len(seen))


def denominators():
    rs_checked=0
    for d,f in factors_sieve(13):
        q=d**6
        actual={x for x in range(q) if gcd(x,d)==1 and (x**6-1)%q==0}
        assert set(roots(f))==actual
        rs_checked+=len(actual)
    lattice_sets=0
    for d,f in factors_sieve(35):
        for r in roots(f):
            for g in (1,2,3,7,42):
                M=72
                a=set(triangle(d**6,r,g,M))
                b={(u,v) for v in range(g,M,g) for u in range(v+1,M+1) if (u-r*v)%(d**6)==0}
                assert a==b
                lattice_sets+=1
    # Positive control on a known nontrivial 3-vs-3 identity after moving two terms.
    u,v,d=725,239,3
    left=(141,960);right=(831,918)
    assert u**6-v**6==sum(x**6 for x in right)-sum(x**6 for x in left)
    n=(u**6-v**6)//d**6
    assert n==sum((x//d)**6 for x in right)-sum((x//d)**6 for x in left)
    r=u*pow(v,-1,d**6)%d**6
    assert (u,v) in set(triangle(d**6,r,1,u))
    # End-to-end differential census from all raw U,V with no CRT roots.
    H=60
    N=4*H**6
    rules=[]
    for m in (13,19,37,43,49,64,81,127):
        p={x**6%m for x in range(m)}
        q={(x+y)%m for x in p for y in p}
        rules.append((m,{(x+y)%m for x in q for y in q}))
    brute=set()
    full=set()
    for d in range(1,11):
        M=1+iroot(N*d**6//6,5)
        for u in range(2,M+1):
            for v in range(1,u):
                if gcd(gcd(u,v),d)>1:continue
                n,r=divmod(u**6-v**6,d**6)
                if r or n>N:continue
                if 4<=n and all(1<=n%m<=4 for m in (7,8,9)) and all(n%m in good for m,good in rules):brute.add((n,u,v,d))
                content=1
                for p in (2,3,7):
                    while n%(content*p)**6==0:content*=p
                m=n//content**6
                if 4<=m<=4*(H//content)**6 and all(1<=m%k<=4 for k in (7,8,9)) and all(m%k in good for k,good in rules):
                    full.add((n,u,v,d))
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'generated'
        with redirect_stdout(StringIO()):run(H,1,10,f)
        prod={tuple(map(int,l.split())) for l in f.read_text().splitlines()}
        with redirect_stdout(StringIO()):run(H,1,10,f,full=True)
        actual_full={tuple(map(int,l.split())) for l in f.read_text().splitlines()}
    assert brute==prod and full==actual_full and brute and len(full)>len(brute)
    return dict(root_checks=rs_checked,lattice_boxes=lattice_sets,known_signed_identity=[725,239,3],end_to_end_primitive=len(brute),end_to_end_full=len(full))


if __name__=='__main__':
    print(json.dumps(dict(lattices=denominators(),four_sums=independent_matches(sys.argv[1])),indent=2))
