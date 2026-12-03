"""Direct finite-field witnesses for all five cubic equations (no ramification characters)."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd,prod
from pathlib import Path
import argparse,json,os,subprocess
from sympy import factorint,sqrt_mod
base=Path(__file__).resolve().parent.parent

def forms(m,n):return m,n,m-n,m+n,m*m+n*n
def enumerate_assignments(H):
    f={int(p):v for p,v in factorint(H).items()}
    factors=[(p,v%3) for p,v in f.items() if p!=2 and v%3]
    result=set()
    # First choose an owner for every nontrivial cube-class prime.
    for owners in product(*(range(4+(p%4==1)) for p,v in factors)):
        for even in (0,1):
            row=[1]*5
            row[even]=2**((f.get(2,0)-1)%3)
            for owner,(p,v) in zip(owners,factors):row[owner]*=p**v
            result.add((even,tuple(row)))
    return result

@cache
def character_representatives(p):
    if p%3!=1:return [1]
    a=2
    while pow(a,(p-1)//3,p)==1:a+=1
    return [1,a,a*a%p]

@cache
def ramified_pairs(p,i):
    # m or n is a unit. Normalize its cubic unit class, then solve the
    # one vanishing binary form. This lists every pair modulo common cube scaling.
    if i==0:directions=[(0,1)]
    elif i==1:directions=[(1,0)]
    elif i==2:directions=[(1,1)]
    elif i==3:directions=[(-1,1)]
    else:directions=[(int(x),1) for x in sqrt_mod(-1,p,all_roots=True)]
    return [tuple(x%p for x in forms(m*s,n*s)) for m,n in directions for s in character_representatives(p)]

def direct_ramification(row,primes):
    for p in primes:
        if p in (2,3):continue
        owner=next((i for i in range(5) if row[i]%p==0),None)
        if owner is None:continue
        cacheinv=[pow(c,-1,p) if c%p else 0 for c in row]
        def match(i,n):
            if row[i]%p==0:return n==0
            return n==0 or p%3!=1 or pow(n*cacheinv[i]%p,(p-1)//3,p)==1
        if not any(all(match(i,n) for i,n in enumerate(formrow)) for formrow in ramified_pairs(p,owner)):
            return False
    return True

class Local:
    # A possible pair (m,n) contributes one bit. For each form, pre-index on
    # its actual residue. Check by intersecting all five masks.
    def __init__(self,p,q):
        self.q=q;cubes={pow(w,3,q) for w in range(q)}
        self.masks=[]
        for even in range(2 if p==2 else 1):
            pairs=[(m,n) for m,n in product(range(q),repeat=2) if gcd(gcd(m,n),p)==1 and
                   (p!=2 or (m%2==even and n%2!=even))]
            cols=[[bytearray((len(pairs)+7)//8) for residue in range(q)] for i in range(5)]
            for j,(m,n) in enumerate(pairs):
                for i,v in enumerate(forms(m,n)):cols[i][v%q][j//8]|=1<<(j%8)
            masks=[]
            for col in cols:
                bits=[int.from_bytes(b,'little')for b in col]
                choices=[]
                for c in range(q):
                    possible=0
                    for s in cubes:possible|=bits[c*s%q]
                    choices.append(possible)
                masks.append(choices)
            self.masks.append(masks)
    def passes(self,e,r):
        m=self.masks[e%len(self.masks)];bits=m[0][r[0]%self.q]
        for i in range(1,5):bits&=m[i][r[i]%self.q]
        return bool(bits)

def main():
    file=base/'fibres-30000.json'
    data=json.loads(file.read_text()); points=[x['point'] for x in data]
    assert len(set(tuple(p) for p in points))==len(points)
    assert all(0<a<=b<=c<=30000 and a**6+b**6+c**6==3*h*h and gcd(a,b,c)==1 for a,b,c,h in points)
    # Plant exact Euclidean triples with cube-rational lifts. Count factors lost
    # when coefficients contain prime cubes or when both mod-2 choices survive.
    def cubefree(x):return prod(int(p)**(v%3) for p,v in factorint(x).items())
    plants={}
    for m in range(2,20):
        for n in range(1,m):
            if gcd(m,n)==1 and (m-n)%2:
                row=forms(m,n); h=cubefree(2*prod(row))
                plants.setdefault(h,set()).add((m%2,tuple(cubefree(v) for v in row)))
    coeff=set(plants)|set(p[-1] for p in points)
    primes=sorted({int(p) for h in coeff for p in factorint(h)}|{2,3})
    code='p=['+','.join(map(str,primes))+'];print([#p,vecmin(vector(#p,i,isprime(p[i])))]);'
    gp=subprocess.run([os.environ.get('GP','gp'),'-q','-f'],input=code+'\n',text=True,capture_output=True,check=True)
    assert not gp.stderr and gp.stdout.strip()==f'[{len(primes)}, 1]'
    rows={h:enumerate_assignments(h) for h in coeff}
    assert all(len(rows[x['H']])==x['total'] for x in data)
    for h in rows:
        f=list(factorint(h));assert prod(int(p)**v for p,v in factorint(h).items())==h
        rows[h]={(e,r) for e,r in rows[h] if direct_ramification(r,f)}
    assert all(len(rows[x['H']])==x['ramified'] for x in data)
    for p,q in [(2,8),(3,9),(7,7),(13,13),(19,19),(2,16),(3,27),(7,49),(31,31),(37,37),(43,43),(61,61),(67,67),(73,73),(79,79),(97,97),(103,103),(109,109),(127,127)]:
        t=Local(p,q)
        rows={h:{(e,r) for e,r in v if t.passes(e,r)} for h,v in rows.items()}
    assert all(v<=rows[h] for h,v in plants.items())
    for x in data:
        survivors={(e,tuple(r)) for e,r in x['rows']}
        assert survivors==rows[x['H']] and len(survivors)==2
        assert all(r[2:]==(1,1,1) and r[1-e]==1 for e,r in survivors)
    print('Verified:',len(points),'K3 points;',sum(x['total'] for x in data),'allocations;',
          sum(x['ramified'] for x in data),'after ramified tests;',sum(len(rows[x['H']]) for x in data),'after other moduli.')
    print('PARI-proved primes, including positive controls:',len(primes))
    print('Planted Euclidean parameter pairs with exact cube-class matches:',sum(map(len,plants.values())))
if __name__=='__main__':main()
