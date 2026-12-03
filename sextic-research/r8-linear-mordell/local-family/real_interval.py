"""Certify a positive member of the progression by outward-rounded dyadic intervals."""
from pathlib import Path
import json

SCALE = 1 << 3072


class Interval:
    def __init__(self, lo, hi):
        self.lo,self.hi=lo,hi

    @staticmethod
    def integer(x):
        return Interval(x*SCALE,x*SCALE)

    def __add__(self,r):
        return Interval(self.lo+r.lo,self.hi+r.hi)

    def __sub__(self,r):
        return Interval(self.lo-r.hi,self.hi-r.lo)

    def __mul__(self,r):
        prods=[u*v for u in (self.lo,self.hi) for v in (r.lo,r.hi)]
        return Interval(min(prods)//SCALE,-((-max(prods))//SCALE))

    def __truediv__(self,r):
        if r.lo<=0<=r.hi:raise ValueError('division interval crosses zero')
        pairs=[(u*SCALE,v) for u in (self.lo,self.hi) for v in (r.lo,r.hi)]
        return Interval(min(a//b for a,b in pairs),max(-((-a)//b) for a,b in pairs))


I=Interval.integer
P=(I(3),I(36))


def add(P,Q,double):
    x,y=P;u,v=Q
    if double:
        m=(I(3)*x*x+I(96)*x+I(279))/(I(2)*y)
    else:
        m=(v-y)/(u-x)
    w=m*m-I(48)-x-u
    return w,m*(x-w)-y


def multiply(n):
    S=P
    for bit in bin(n)[3:]:
        S=add(S,S,True)
        if bit=='1':S=add(S,P,False)
    return S


def main():
    c=json.loads(Path(__file__).with_name('certificate.json').read_text())
    for j in range(32):
        n=c['n0']+j*c['step']
        x,y=multiply(n)
        if 0<x.lo<=x.hi<3*SCALE:
            lo=(x.lo*10**12)//SCALE
            hi=-((-x.hi*10**12)//SCALE)
            print('j =',j)
            print('n =',n)
            print(f'{lo}/10^12 <= x(nP) <= {hi}/10^12')
            return
    raise ValueError('no positive member found in the declared search')


if __name__=='__main__':
    main()
