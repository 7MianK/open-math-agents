"""Check the recorded final eliminations independently on finite residue fields."""
import functools
import itertools
import json
import math
from pathlib import Path
from sympy import sqrt_mod

ROOT=Path(__file__).parent
MODS=[(3,9),(2,64),(7,7),(13,13),(19,19),(31,31),(37,37),(43,43),(3,27),(7,49),(13,169),
      (19,361),(31,961),(37,1369),(43,1849),(5,125)]+[(p,p) for p in range(61,401)
            if p%6==1 and all(p%d for d in range(2,math.isqrt(p)+1))]

def mul(z,w):
    a,b=z;c,d=w
    return a*c-b*d,a*d+b*c

def power(z,k):
    r=(1,0)
    for _ in range(k):r=mul(r,z)
    return r

@functools.cache
def prime_split(p):
    if p==2:return 1,1
    a,b=p,int(sqrt_mod(-1,p))
    while b*b>p:a,b=b,a%b
    y=math.isqrt(p-b*b)
    assert b*b+y*y==p
    return b,y

@functools.cache
def table(p,m):
    cubes={pow(t,3,m) for t in range(m)}
    charts=[(1,t) for t in range(m)]+[(t,1) for t in range(0,m,p)]
    return cubes,{(a%m,b%m) for a,b in (power(z,6) for z in charts)}

@functools.cache
def passes(p,m,a,b):
    cubes,coords=table(p,m)
    return any((x%p or y%p) and x in cubes and y in cubes for x,y in
               (((a*h-b*k)%m,(b*h+a*k)%m) for h,k in coords))

def gaussian(fac):
    dirs={(1,0)}
    for p,e in fac.items():
        if not e%6:continue
        a,b=power(prime_split(p),e%6)
        dirs={mul(z,(a,sign*b)) for z in dirs for sign in [-1,1]}
    for p,m in MODS:
        dirs={z for z in dirs if passes(p,m,z[0]%m,z[1]%m)}
        if not dirs:return True
    for p,e in fac.items():
        if p%12!=1 or not e%6:continue
        i=int(sqrt_mod(-1,p))
        out=set()
        for a,b in dirs:
            ab=[(a+b*i)%p,(a-b*i)%p]
            assert ab.count(0)==1
            if pow(max(ab)*pow(2,-1,p)%p,(p-1)//3,p)==1:out.add((a,b))
        dirs=out
    return not dirs

def split_mod(b,c,m):
    p=next(p for p in range(2,m+1) if m%p==0)
    sixths={pow(x,6,m) for x in range(m)}
    B={b*x%m for x in sixths};C={c*x%m for x in sixths}
    return any((u%p or v%p) and (u*u+v*v)%m in B and (u**4-u*u*v*v+v**4)%m in C
               for u,v in itertools.product(range(m),repeat=2))

def ramification_possible(b,c,fac):
    for p in fac:
        if b%p==0 and p>3 and pow(3*c%p,(p-1)//2,p)!=1:return False
        if c%p==0:
            assert p%12==1
            z=(1+int(sqrt_mod(-3,p)))*pow(2,-1,p)%p
            if pow((1+z)*b%p,(p-1)//2,p)!=1:return False
    return True

def cyclotomic(row,fac):
    allowed={(1,1)}
    for p,e in fac.items():
        k=p**(e%6)
        if k==1:continue
        allowed={(b*k,c) for b,c in allowed}|({(b,c*k) for b,c in allowed} if p%12==1 else set())
    for b,c,why in row['cyclotomic']['assignments']:
        allowed.remove((b,c))
        if why=='square_quartic':
            assert math.isqrt(c)**2==c and (2 not in fac or any((e-(p==2))%6 for p,e in fac.items()))
        elif why.startswith('modulo_'):assert not split_mod(b,c,int(why.split('_')[1]))
        else:assert why=='ramified' and not ramification_possible(b,c,fac)
    return not allowed

if __name__=='__main__':
    j=json.loads((ROOT/'coordinate-13.json').read_text())['locally_soluble']
    records=json.loads((ROOT/'coordinate-proof.json').read_text())
    assert len(j)==len(records)
    cert=[0,0]
    for source,row in zip(j,records):
        assert source['h']==row['h'] and source['q']==row['q'] and source['residual']==row['residual']
        fac={int(p):v for p,v in source['factors'].items()}
        if gaussian(fac):cert[0]+=1
        else:
            assert 'cyclotomic' in row and cyclotomic(row,fac)
            cert[1]+=1
    planted_n=5**6+44**6
    from sympy import factorint
    assert not gaussian(factorint(planted_n))
    print(json.dumps(dict(gaussian=cert[0],cyclotomic=cert[1],positive_gaussian_control=planted_n),indent=2))
