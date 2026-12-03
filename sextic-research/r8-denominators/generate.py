"""Generate first-seed denominator rows and nonintegral, primitive positive controls."""
import argparse
from math import gcd

def seed():
    a,b=235298,75087
    assert a+b==310385 and gcd(a,b)==1
    n,r=divmod((a+b)**6-a**6-b**6,42**6)
    assert not r and n==131944506981915861938433
    return n

def gaussian(u,v):
    # Nonzero coordinates of (u+iv)^6. Their norm is d^6 and divides
    # y^6+z^6, giving an integral N for the nonintegral planted tuple.
    d=u*u+v*v
    y,z=1,0
    for _ in range(6):y,z=y*u-z*v,y*v+z*u
    x=d;xs=sorted((x,abs(y),abs(z)));n,r=divmod(sum(x**6 for x in xs),d**6)
    assert min(xs)>0 and r==0 and gcd(d,*xs)==1 and not all(x%d==0 for x in xs)
    return n,d,*xs

def controls():
    samples=[(164634914,5,5,44,117)] + [gaussian(u,v) for u,v in [(1,4),(3,4),(1,6),(1,8)]]
    # All three coordinates are nonintegral in each of these exact examples.
    samples.extend([(119488106,11,1,134,243), (52223218050,17,55,857,976),
                    (173083749177,23,50,212,1717), (5424011734025,29,48,2710,3761),
                    (72655400010153,41,22,7235,7658), (30393537102434,53,100,4439,9345)])
    n,d,x,y,z=samples[6]
    m=2701
    samples.append((n*m**6,d,x*m,y*m,z*m))
    assert samples[-1][0]*d**6 >= 2**126
    for n,d,x,y,z in samples:
        assert 0<x<=y<=z and gcd(d,x,y,z)==1 and x**6+y**6+z**6==n*d**6
    return samples

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('first',type=int,nargs='?',default=1);p.add_argument('last',type=int,nargs='?',default=0);p.add_argument('--controls',action='store_true');a=p.parse_args()
    if a.controls:
        for point in controls():print(*point)
    for d in range(a.first,a.last+1):print(seed(),d,0,0,0)
