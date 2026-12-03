"""Reconstruct the positive cubic seeds, verify their residues, and certify residual factorizations."""
from pathlib import Path
from itertools import combinations_with_replacement,product
from math import gcd,prod,isqrt
from collections import Counter
from sympy import primerange
import json,os,subprocess
root=Path(__file__).parent
def small_primes():return [int(p) for p in primerange(5,401) if p%4==3]
def valuations(n,p):
    i=0
    while n%p==0:n//=p;i+=1
    return i,n
def test(r,fac):
    for p,mod in ((2,8),(3,9)):
        v,u=valuations(r,p)
        if (u*p**(v%6))%mod not in (1,2):return p
    for p,e in fac.items():
        if p%4==3 and e%6:return p
    for p,res in small.items():
        v,u=valuations(r,p)
        if u%p not in res:return p
    return 0
def candidates(f,u,b,c):
    A=[u,b,c]
    for p in (2,3,7):
        if f%p==0:return False
        good=[a for a in A if a%p]
        if len(good)!=1 or (f**6-good[0]**6)%p**6:return False
    return gcd(*A)==1
def naive(bound):
    cubes={x**3:x for x in range(1,bound+1)}
    pairs={}
    for a,b in combinations_with_replacement(range(1,bound),2):
        pairs.setdefault(a**3+b**3,[]).append((a,b))
    rows=set()
    for f in range(1,bound+1):
        for c in range(1,f):
            for a,b in pairs.get(f**3-c**3,()):
                if b<=c and candidates(f,a,b,c):rows.add((f,a,b,c))
    return rows
small={}
for p in small_primes():
    single={pow(x,6,p) for x in range(p)}
    small[p]={(x+y)%p for x in single for y in single}
def canonical(f,a,b,c):return f,*sorted((a,b,c))
def main():
    rows=[tuple(map(int,x.split())) for x in (root/'seeds.txt').read_text().splitlines()]
    assert len({canonical(*r) for r in rows})==len(rows)
    # The small direct census includes all cubic identities before testing 7, and the
    # following planted larger seed checks a nonempty comparison at the first real height.
    assert naive(400)=={canonical(*r) for r in rows if r[0]<=400}
    for r in rows:
        f,a,b,c=r
        assert f**3==a**3+b**3+c**3 and candidates(*r)
    inputs=[(f**6-a**6-b**6-c**6)//42**6 for f,a,b,c in rows]
    assert all(k*42**6==f**6-a**6-b**6-c**6 for k,(f,a,b,c) in zip(inputs,rows))
    for x,y in combinations_with_replacement(range(1,22),2):
        from sympy import factorint
        assert not test(x**6+y**6,factorint(x**6+y**6))
    expr='\n'.join('a=factor('+str(k)+'); print([Vec(a[,1]),Vec(a[,2]),vecmin(vector(matsize(a)[1],i,isprime(a[i,1])))]);' for k in inputs)
    raw=subprocess.run([os.environ.get('GP','gp'),'-q','-f'],input=expr,text=True,capture_output=True,check=True)
    assert not raw.stderr
    records=[]
    for row,r,out in zip(rows,inputs,raw.stdout.splitlines(),strict=True):
        ps,vs,ok=json.loads(out);fac=dict(zip(ps,vs))
        assert ok==1 and prod(p**k for p,k in fac.items())==r
        obstruction=test(r,fac)
        records.append(dict(cubic=row,R=r,factorization=list(fac.items()),obstruction=obstruction))
    print('seeds',len(rows),'everywhere-local',sum(rec['obstruction']==0 for rec in records), 'inclined',Counter(rec['obstruction'] for rec in records).most_common(8))
    (root/'certificate.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
