"""Independent finite Gaussian checks and joins back to the live CSV."""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from math import prod,gcd,isqrt
from hashlib import sha256
from collections import Counter
from sympy import sqrt_mod,integer_nthroot
import json,sys
from sources import root,data
@lru_cache(None)
def charts(p,e):
    q=p**e
    def sixth(x,y):
        a=x*x-y*y;b=2*x*y
        return ((a*a*a-3*a*b*b)%q,(3*a*a*b-b*b*b)%q)
    return q,{pow(i,3,q) for i in range(q)},[sixth(i,1) for i in range(q)]+[sixth(1,i) for i in range(0,q,p)]
def gauss(n,fac,rows):
    # Each p^e sits on one conjugate with independent orientations, and 2 has only one.
    assert len(rows)==2**sum(p!=2 for p,e in fac)
    seen=set()
    for a,b,r in rows:
        assert a*a+b*b==n and gcd(a,b)==1
        # Identify actual prime-ideal choices with fixed residue-root orientation.
        key=tuple((a+b*int(sqrt_mod(-1,p)))%p==0 for p,e in fac if p!=2)
        assert key not in seen;seen.add(key)
        if r is None:continue
        if r[0]=='chart':
            q,cubes,directions=charts(r[1],r[2])
            assert all((a*x-b*y)%q not in cubes or (a*y+b*x)%q not in cubes for x,y in directions)
        else:
            tag,p=r;assert tag=='ram' and p%12==1
            i=int(sqrt_mod(-1,p))
            roots=[(a+b*i)%p,(a-b*i)%p];assert roots.count(0)==1
            assert pow(max(roots)*pow(2,-1,p)%p,(p-1)//3,p)!=1
def main(fp):
    src=list(data(fp));found=set()
    for n,fac,ii in json.loads((root/'everywhere.json').read_text()):
        assert prod(p**e for p,e in fac)==n
        for idx,f,jj,g in ii:
            assert src[idx][0]==f
            raw=sum((src[idx][1][j]//g)**6 for j in jj)
            assert raw%n==0 and integer_nthroot(raw//n,6)[1]
        found.add(n)
    sol=json.loads((root/'descent.json').read_text())
    assert {r[0] for r in sol}==found
    middle=json.loads((root/'middle-input.json').read_text())
    local={n:fac for n,fac,ii in json.loads((root/'everywhere.json').read_text())}
    for key,(fac,count,rows) in middle.items():
        n=int(key);assert prod(p**e for p,e in fac)==n
        for h,(hits,(idx,f,jj,i,j,sg,g)) in rows:
            assert src[idx][0]==f
            old=[src[idx][1][q] for q in jj];new=abs(old[i]+sg*old[j])
            assert h==(64*sum(v**6 for v in old)-new**6)//g**6
            assert h%n==0 and integer_nthroot(h//n,6)[1]
        local[n]=fac
    mid=[json.loads(l) for l in (root/'middle-certs.jsonl').read_text().splitlines()]
    assert {n for n,g,d,j in mid}==set(map(int,middle))
    for n,g,d,j in sol+mid:gauss(n,local[n],g)
    print('Exact source reconstruction and independent residue-chart checks for',len(sol),'+',len(mid),'global Gaussian lists.')
    quarts={sum((a[i]//g)**6 for i in jj) for _,a in src for jj in combinations(range(7),4) for g in [gcd(*(a[i] for i in jj))]}
    fc={};records={};fsum=sha256();rsum=sha256()
    for p in sorted((root/'factor-chunks').glob('*.txt')):
        fsum.update(p.read_bytes());z=(root/'reverse-sieve'/p.name);rsum.update(z.read_bytes())
        for line in p.read_text().splitlines():
            n,k,*fields=map(int,line.split());f=list(zip(fields[::2],fields[1::2]));assert len(f)==k and prod(p**e for p,e in f)==n and n not in fc;fc[n]=f
        for line in z.read_text().splitlines():
            n,raw,mod,fin,*tail=map(int,line.split());assert fin==0 and not tail;records[n]=(raw,mod)
    assert set(fc)==set(records)==quarts and len(quarts)==31815
    print('Exact quartet union',len(quarts),'allocations',sum(x[0] for x in records.values()),'surviving modular rows',sum(x[1] for x in records.values()),'final zero for all.')
    print('Factor digest',fsum.hexdigest(),'residue digest',rsum.hexdigest())
if __name__=='__main__':main(Path(sys.argv[1]))
