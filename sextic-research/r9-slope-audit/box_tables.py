"""Independent raw primitive congruence tables plus multiplicative denominator enumeration."""
from itertools import product
from pathlib import Path
from math import gcd
from sympy import primerange
import sys
N=131944506981915861938433

def allowed(p,m,n):
    cube=sorted({x**3%m for x in range(m)}); Ws={n*w**6%m for w in range(m)}
    finite=set();inf=set();inv_chart=set(range(0,m,p))
    # z=1 gives all and only finite slices from this chart.
    for u,v in product(cube,repeat=2):
        if (1+u*u+v*v)%m in Ws:finite.add((u+v)%m)
    # x=1 and z a nonunit; include all slope residues compatible with the two equations.
    for u,z in product(cube,[z for z in cube if not z%p]):
        if (1+u*u+z*z)%m not in Ws:continue
        if (1+u)%m==z==0:return set(range(m)),inv_chart
        finite.update(s for s in range(m) if (1+u-s*z)%m==0)
        inf.update(s for s in inv_chart if (z-s*(1+u))%m==0)
    return finite,inf

def preden(H):
    # For every denominator separately, combine the contribution of its exact p-adic exponent.
    sp=[0]*(H+1)
    for p in primerange(2,H+1):
        for k in range(p,H+1,p):sp[k]=p
    pd={p:(p<5 or not N%p or pow(N*pow(2,-1,p)%p,(p-1)//gcd(6,p-1),p)==1) for p in set(sp) if p}
    ok=bytearray([0])*(H+1);ok[1]=1
    for k in range(2,H+1):
        p=sp[k];m=k;e=0
        while m%p==0:m//=p;e+=1
        ok[k]=ok[m] and (pd[p] or not e%3)
    return [i for i in range(1,H+1) if ok[i]]

def main():
    root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True);tests=[]
    for p,m in [(2,128),(3,243),(7,49)]+[(p,p) for p in primerange(5,501) if p!=7]:
        finite,inf=allowed(p,m,N)
        if len(finite)+len(inf)==m+m//p:continue
        tests.append((m,finite,inf,p))
    def tab(t):
        m,fin,inf,p=t
        return [ ''.join('1' if ((a*pow(b,-1,m)%m in fin) if b%p else (a%p!=0 and b*pow(a,-1,m)%m in inf)) else '0' for a in range(m)) for b in range(m)]
    with (root/'tables').open('w') as out:
        for t in sorted(tests,key=lambda x:(len(x[1])+len(x[2]))/(x[0]+x[0]//x[3])):
            print(t[0],*tab(t),file=out)
    den=preden(10**6);(root/'den').write_text(''.join(f'{b}\n' for b in den));print(len(tests),'nontrivial tables;',len(den),'admissible denominators.')
if __name__=='__main__':main()
