"""Exact rational orbit checks, positive 3-adic controls and polynomial identities."""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import json

def vunit(x):
    a,b=x.numerator,x.denominator
    assert a
    v=0
    while a%3==0:a//=3;v+=1
    while b%3==0:b//=3;v-=1
    return v,(a*pow(b,-1,9))%9

def issquare(x):
    if not x:return True
    e,u=vunit(x)
    return e%2==0 and u%3==1

def iscube(x):
    if not x:return True
    e,u=vunit(x)
    return e%3==0 and u in (1,8)

def add(p,q):
    if p is None:return q
    if q is None:return p
    x,y=p;z,w=q
    if x==z and y==-w:return None
    m=3*x*x/(2*y) if x==z else (y-w)/(x-z)
    a=m*m-x-z
    return a,m*(x-a)-y

def residue(x,m):
    return (x.numerator*pow(x.denominator,-1,m))%m

def main():
    out=[]
    for A,B,F in [(3,6,13),(3,9,13),(1,3,5),(1,2,11),(1,7,3),(126,252,271),(42,168,877)]:
        q=Q(A**6+B**6,F**6);P=(q,q);R=None
        ncheck=0
        for n in range(1,17):
            R=add(R,P)
            if R is None:continue
            x,y=R;assert y*y==x**3+q*q*(1-q)
            assert not(issquare(-x/q) and iscube(y/q))
            ncheck+=1
        e,u=vunit(q);row=[A,B,F,e,u,ncheck]
        if e>0:
            # Genuine local point on the original sextic chart, with r=1.
            m=3**8;value=residue(1-2*q,m)
            s=next(i for i in range(1,m) if pow(i,6,m)==value)
            assert (s**6+2*residue(q,m)-1)%m==0 and value%9==1
            row.append(s)
        out.append(row)
    print(json.dumps(out))
    # Independent functional checks for the two maps and the branch at x=-1.
    for s in map(Q,(-3,-2,-1,1,2,3)):
        X=s+1/s
        square=s**6-14*s**3+1
        assert square*(s+1)**2/s**4==(X+2)*(X**3-3*X-14)
        if X!=-2:
            a=-16/(X+2)
            assert 256*(X**3-3*X-14)/(X+2)**3 == a**3+9*a*a+96*a+256
    assert (-1)**6-14*(-1)**3+1==16
if __name__=='__main__':main()
