from math import gcd
from functools import lru_cache
from pathlib import Path
from sympy import symbols,factor_list,Poly,primerange,integer_nthroot,factorint,isprime
from pencil import values,strong
import json,sys
HERE=Path(__file__).resolve().parent
t=symbols('t');w=3-t
A=3*w**2+1-t**6-6*t**3*w
F=A+12*t**3*w
C=t*(3*w**2-1+t**6-6*w)
B=C+12*t*w
pol=Poly((F**6-A**6-B**6-C**6).expand(),t).exquo(Poly(2*t**3*(1-t)**3,t))
coef=list(map(int,pol.all_coeffs()))
def calc(x,y):
    a=x*x;z=a+2*y*y
    r=coef[0];bb=z
    for k in coef[1:]:
        r=a*r+k*bb;bb*=z
    return 16*r
@lru_cache(None)
def prep(p,m):
    vals=values(m)
    return ([calc(x,1)%m in vals for x in range(m)],[calc(1,y)%m in vals for y in range(0,m,p)])
def scan(bound):
    stages=[(2,64),(3,729),(7,343)]+[(p,p) for p in primerange(11,332) if p%4==3]
    ready=[(p,m,*prep(p,m)) for p,m in stages]
    print('slope masks',[(p,sum(f)+sum(g),len(f)+len(g)) for p,m,f,g in ready[:7]],flush=True)
    out=[];n=0
    for x in range(1,bound+1):
        for y in range(1,bound+1):
            if gcd(x,y)>1:continue
            for p,m,f,g in ready:
                if y%p:
                    if not f[x*pow(y,-1,m)%m]:break
                else:
                    if not g[(y*pow(x,-1,m)%m)//p]:break
            else:
                n+=1
                r=calc(x,y)
                if r>0 and not strong(r):out.append([x,y,r])
    print('Initial local masks',n,'after normalized and inert screening',len(out),flush=True)
    (HERE/f'squarepencil-{bound}.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':scan(int(sys.argv[1]))
