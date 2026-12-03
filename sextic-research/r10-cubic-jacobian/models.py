from pathlib import Path
from itertools import product
from math import gcd
from sympy import Poly,symbols,primerange
from sympy.ntheory.modular import crt
N=4290108527655447713747049;Q=75265061888692065153457;A,B,i,j=symbols('A B i j');f=A**3+735*A*A*B+36015*A*B*B+8506257*B**3

def gauss(L,M):
    prod=lambda u,v:u[0]*v[0]+(256**2)*u[1]*v[1]
    while True:
        if prod(L,L)>prod(M,M):L,M=M,L
        k=(2*prod(L,M)+prod(L,L))//(2*prod(L,L))
        if not k:return L,M
        M=tuple(y-k*x for x,y in zip(L,M))

def generate():
    for root in [1,7,17]:
        r=int(crt([19,3,Q],[root,0,57648832211688932560281])[0]);assert f.subs({A:r,B:1})%N==0
        P,T=gauss((N,0),(r,1));assert abs(P[0]*T[1]-P[1]*T[0])==N
        pol=Poly(f.subs({A:P[0]*i+T[0]*j,B:P[1]*i+T[1]*j}).expand()/N,i,j);g=[int(pol.coeff_monomial(i**a*j**(3-a))) for a in range(3,-1,-1)];assert Poly(sum(c*i**(3-r)*j**r for r,c in enumerate(g)),i,j)==pol
        yield P,T,g

if __name__=='__main__':
    for P,T,co in generate():print(*P,*T,*co)
