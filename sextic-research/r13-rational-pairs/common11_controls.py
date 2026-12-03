from math import gcd,prod
from pathlib import Path
from match_controls import bases
d=11;m=d**6
def mask(u,v):return sum((1<<j) for j,p in enumerate((2,3,7)) if (u%p==0)!=(v%p==0))
def scale(l):return 42//prod(p for j,p in enumerate((2,3,7))if l>>j&1)
def example(l,r):
    L=scale(l);R=scale(r);avail={}
    for v in range(1,200):
        for u in range(1,v+1):
            z=R**6*(u**6+v**6)%m
            if z and mask(u,v)&r==r:avail[z]=(u,v)
    for v in range(1,200):
        for u in range(1,v+1):
            z=L**6*(u**6+v**6)
            if (-z)%m not in avail or mask(u,v)&l!=l:continue
            uu,vv=avail[-z%m];S=z+R**6*(uu**6+vv**6);assert S%m==0
            for f in range(101,50000):
                if gcd(f,42)!=1:continue
                a=7^l^r
                B=bases(a,f)
                if B and (f**6-B[0]**6-S//m)%42**6==0:return (l,r,f,B[0],u,v,uu,vv,S)
            break
    raise ArithmeticError(l,r)
if __name__=='__main__':
    cases=[example(l,r) for l,r in [(0,0),(1,4)]]
    Path('common11-control-input.txt').write_text(''.join(' '.join(map(str,z))+'\n' for z in cases))
    print(cases)
