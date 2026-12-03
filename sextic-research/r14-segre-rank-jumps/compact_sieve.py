"""Minimize the modulus and number of primes for the two-generator sieve."""
from group_sieve import *
from functools import cache
from itertools import combinations,product
rows=json.loads((ROOT/'screened.json').read_text())
import os
idx=int(os.environ.get('JUMP_INDEX','47'))
ROOT=ROOT/('breadth1000' if idx==1105 else '')
rows=json.loads((ROOT/'screened.json').read_text())
k,A,B,F,S,T,c,_=rows[idx]
cert=json.loads((ROOT/'viable-jumps.json').read_text())[str(idx)]['data']
P,Q=cert['marked'],cert['additional']
@cache
def data(p):
    squares=[0]*p
    for y in range(p):squares[y*y%p]+=1
    n=1+sum(squares[(x**3+16*k*k)%p] for x in range(p))
    return n,images(p,k,c,S,T)
def run(M,allcosets,pto=400):
    alive={(i,j,l) for i in range(M) for j in range(M) for l in (range(3) if allcosets else range(1)) if allcosets or i%3==1 and j%3==0}
    start=len(alive);conditions={}
    for p in primerange(5,pto+1):
        if (k*S*T*F)%p==0:continue
        n,Y=data(p);m=gcd(n,M);d=n//m
        pp,qq,rr=[times(d,z,p) for z in (reduce(P,p),reduce(Q,p),(0,4*k%p))]
        if pp is None and qq is None and rr is None:continue
        proj={times(d,z,p) for z in Y}; U,V,H=powers(pp,m,p),powers(qq,m,p),powers(rr,3,p)
        cs={(i%m,j%m,l) for i,j,l in alive}; fit={(i,j,l) for i,j,l in cs if plus(plus(U[i],V[j],p),H[l],p) in proj}
        new={(i,j,l) for i,j,l in alive if (i%m,j%m,l) in fit}
        if len(new)<len(alive):conditions[p]=len(new)
        alive=new
        if not alive:break
    return [M,allcosets,start,len(alive),conditions]
if __name__=='__main__':
    out=[]
    for M,ac in [(2,1),(3,1),(4,1),(6,1),(9,1),(12,1),(18,1),(24,1),(2*3*5,1),(3,0),(6,0),(9,0),(12,0),(18,0),(24,0),(30,0)]:
        v=run(M,ac);print(v,flush=True);out.append(v)
    (ROOT/'compact-sieve.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
