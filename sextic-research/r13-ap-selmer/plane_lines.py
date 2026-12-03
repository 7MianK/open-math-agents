"""Gauss-reduced CRT lattices for signed primitive points on P(U,V)=NW^3."""
from pathlib import Path
from itertools import product
import sys
from batch import HERE
sys.path.insert(0,str(HERE.parent/'r12-ap-reverse'))
from lattice import reduced,gp

def intervals(M,r,Z):
    (a,b),(c,e)=reduced(M,r)
    corners=[a*y-b*x for x in (-Z,Z) for y in (1,Z)]
    for j in range(-(-min(corners)//M),max(corners)//M+1):
        lo,hi=-10**100,10**100
        for u,v in ((a,-Z-c*j),(-a,c*j-Z),(b,1-e*j),(-b,e*j-Z)):
            if u>0:lo=max(lo,-(-v//u))
            elif u<0:hi=min(hi,v//u)
            elif v>0:lo,hi=1,0;break
        if lo<=hi:yield a*lo+c*j,b*lo+e*j,a if lo<hi else 0,b if lo<hi else 0,hi-lo+1

def job(N,ps,Z,case):
    print('N',case,N)
    M,rr=1,[0]
    for p in ps:
        assert N%p==0
        prime,roots=gp(f'f=2*x^3+30*x^2+30*x+3;print([isprime({p}),Vec(lift(polrootsmod(f,{p})))]);')[0]
        assert prime==1
        rr=[r+M*((s-r)*pow(M,-1,p)%p) for r in rr for s in roots]
        M*=p
    for r in rr:
        for l in intervals(M,r,Z):print('L',*l)
if __name__=='__main__':
    job(65,[5,13],8,-1)
    job(1262,[631],50,-2)
    job(16829761372931924273,[740945129,22713910537],int(sys.argv[1]),45)
