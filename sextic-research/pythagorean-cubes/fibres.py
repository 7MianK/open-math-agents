"""Test Pythagorean triples whose product lies in a prescribed rational cube class."""
import argparse
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json
from sympy import factorint, sqrt_mod

# m,n,m-n,m+n,m*m+n*n are pairwise coprime for coprime m,n of opposite parity.
def allocate(H):
    f=factorint(H)
    twopower=2**((f.pop(2,0)-1)%3)
    possibilities=[]
    for even in (0,1):
        t=[1]*5
        t[even]=twopower
        possibilities.append((even,t))
    for p,v in f.items():
        if v%3==0:continue
        choices=list(range(5 if p%4==1 else 4))
        possibilities=[(e,[a*(p**(v%3) if j==k else 1) for j,a in enumerate(row)]) for e,row in possibilities for k in choices]
    return [(e,tuple(row)) for e,row in possibilities]

@cache
def tables(p,q):
    cubes={i**3%q for i in range(q)}
    sets=[tuple(sorted({c*a%q for c in cubes})) for a in range(q)]
    images=sorted(set(sets))
    ids=[images.index(s) for s in sets]
    byvalue=[[n for n,img in enumerate(images) if x in img] for x in range(q)]
    valid=[set(),set()]
    for m in range(q):
        for n in range(q):
            if not(m%p or n%p):continue
            values=(m,n,m-n,m+n,m*m+n*n)
            classes=product(*(byvalue[x%q] for x in values))
            if p==2:
                if m%2!=n%2:valid[0 if m%2==0 else 1].update(classes)
            else:valid[0].update(classes)
    if p!=2:valid[1]=valid[0]
    return ids,valid

def ramified(row,fac):
    for p in fac:
        if p<=3 or p%3!=1:continue
        idx=next((j for j,c in enumerate(row) if c%p==0),None)
        if idx is None:continue
        def char(x): return pow(x%p,(p-1)//3,p)
        a,b,d,s,k=row
        if idx==0 and not(char(b)==char(d)==char(s) and char(k)==char(b*b)):return False
        if idx==1 and not(char(a)==char(d)==char(s) and char(k)==char(a*a)):return False
        if idx in (2,3) and not(char(a)==char(b) and char(row[5-idx])==char(2*a) and char(k)==char(2*a*a)):return False
        if idx==4:
            r=int(sqrt_mod(-1,p))
            if not any(char(a)==char(z*b) and char(d)==char((z-1)*b) and char(s)==char((z+1)*b) for z in (r,-r)):return False
    return True

def sieve(h):
    start=allocate(h);fac=list(factorint(h))
    rows=[(even,r) for even,r in start if ramified(r,fac)]
    ram=len(rows)
    for p,q in [(2,8),(3,9),(7,7),(13,13),(19,19),(2,16),(3,27),(7,49),(31,31),(37,37),(43,43),(61,61),(67,67),(73,73),(79,79),(97,97),(103,103),(109,109),(127,127)]:
        if not rows:break
        ids,good=tables(p,q)
        rows=[(e,r) for e,r in rows if tuple(ids[a%q] for a in r) in good[e]]
    return len(start),ram,rows

def check():
    def cube_free(n):
        result=1
        for p,v in factorint(n).items():result*=p**(v%3)
        return result
    for m,n in [(2,1),(3,2),(4,1),(5,4),(8,3),(11,8),(19,16)]:
        prodH=2*m*n*(m**4-n**4)
        H=cube_free(prodH)
        known=tuple(cube_free(w) for w in (m,n,m-n,m+n,m*m+n*n))
        total,ram,rows=sieve(H)
        assert (int(m%2!=0),known) in rows,(m,n,known)
    print('7 planted Pythagorean fibres survived',flush=True)

if __name__=='__main__':
    import sys
    src,dst=map(Path,sys.argv[1:])
    check()
    data=json.loads(src.read_text())
    out=[]
    for pt in data:
        H=pt[-1] if isinstance(pt,list) else pt['H']
        total,ram,rows=sieve(H)
        print('H',H,'assigned',total,'ramified',ram,'surviving',len(rows),flush=True)
        out.append(dict(point=pt,H=H,total=total,ramified=ram,rows=rows))
    dst.write_text(json.dumps(out,indent=2)+'\n')
