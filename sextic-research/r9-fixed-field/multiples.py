"""Exact reduction sieve on odd multiples of a planted rational point."""
from math import gcd
from fractions import Fraction
from target import pdir, seeds, simple
from sympy import primerange

def add(P,Q,B,C,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u:
        if (y+v)%p==0:return None
        lam=(3*x*x+2*B*x+C)*pow(2*y,-1,p)%p
    else:
        lam=(v-y)*pow(u-x,-1,p)%p
    z=(lam*lam-B-x-u)%p
    return z,(lam*(x-z)-y)%p
def filter_one(s,i,bound):
    d,a,b,x,y,z,k=s
    scale=gcd(x+y,z)
    t=Fraction(x-y,scale); K=Fraction(k,scale**3)
    A=9*d*a*a;B=6*d*a**4;C=A*d*(a**6+32*b**6)
    X=A*t*t;Y=4*d*A*t*K
    assert Y*Y==X*(X*X+B*X+C)
    N,pr,es=seeds[i]
    alive=list(range(1,bound+1,2))
    logs=[]
    for p in [p for p in pr if p<6000]+list(primerange(5,1500)):
        if p<=3 or (C*(B*B-4*C)*A*X.denominator*Y.denominator)%p==0:continue
        if p in pr and es[pr.index(p)]%6==0:continue
        roots=sixths={pow(u,6,p) for u in range(p)} if p not in pr else {0}
        def mod(num):return num.numerator*pow(num.denominator,-1,p)%p
        P=mod(X),mod(Y)
        accepted=[];Q=None; j=0
        while True:
            if Q is None:
                ok=(p not in pr and pow(32*N,-1,p) in sixths)
            else:
                u=Q[0]*pow(A,-1,p)%p
                rhs=((a*a+u)*(a**4+14*a*a*u+u*u)+32*b**6)%p
                ok=(rhs==0 if p in pr else rhs*pow(32*N,-1,p)%p in sixths)
            if ok:accepted.append(j)
            Q=add(Q,P,B,C,p);j+=1
            if Q is None:break
        permitted=set(accepted)
        before=len(alive)
        alive=[n for n in alive if n%j in permitted]
        if not any((r%2 or j%2) for r in permitted):
            logs.append((p,j,'excludes every odd multiple',accepted))
            break
        if len(alive)<before:
            logs.append((p,j,len(alive)))
        if not alive:break
    return alive,logs

if __name__=='__main__':
    for d,a,b,i in [(1,7,6,8),(2,330,7,207),(2,420,137,207),(2,420,137,266)]:
        s=next(r for r in simple() if r[:3]==(d,a,b))
        alive,log=filter_one(s,i,1000000)
        print((d,a,b,i),'survivors',alive[:10],'of',len(alive),'stages',log)
