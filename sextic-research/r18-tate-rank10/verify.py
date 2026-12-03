"""Check full split sample, parity characters, and the final exact controls."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
from math import prod,lcm,gcd
import json,sys
from source import data,params
def shape(row):
    r=sorted(row);d=lcm(*(x.denominator for x in r))
    zz=[int((x-r[0])*d) for x in r];g=gcd(*zz);zz=tuple(x//g for x in zz)
    return min(zz,tuple(zz[-1]-x for x in reversed(zz)))
def H(x,b,s):
    return (x-s)*x*x*(x-b)**2+(b*b-b)*x*(x-b)**2+b*b*(x-b)**2+(b**3+b*b)*x*x*(x-b)+b**4*x*x
def addT(b,P):
    x,y=P;m=y/x
    xx=m*m+(1-b)*m+b-x
    return xx,m*(x-xx)-y-(1-b)*xx+b
def twoprime():
    vals=set()
    for a,b in [(1,1),(1,2),(1,3),(1,8)]:
        x=Q(a,a+b)
        vals.update([x,1-x,1/x,1/(1-x),1-1/x,1-1/(1-x)])
    rows=[];shapes=set()
    for Z in combinations_with_replacement(sorted(vals),5):
        if prod(z*(z-1) for z in Z)!=1:continue
        b=-1/prod(Z);s=b*(sum(Z)-2)
        def val(t):return prod(t-b*z for z in Z)
        if all(val(t)==H(t,b,s) for t in range(5)):
            # Leading coefficient is 1, so the difference polynomial has degree at most 4.
            rows.append((b,s,Z));shapes.add(shape(Z))
    assert len(vals)==21 and len(rows)==16 and len(shapes)==6
    for h in shapes:
        fail=False
        for m,p in [(8,2),(9,3),(7,7)]:
            R={t**6%m for t in range(m)}
            if all(sum((n+d*z)**6 for z in h)%m not in R for n in range(m) for d in range(m) if n%p or d%p):
                fail=True
        assert fail
    print('independent two-prime exhaustive check',len(vals),len(rows),len(shapes))
def main(html,raw):
    a4,a6,T,G=data(html);b,r,t,s,u=params(a4,T[0])
    x,y=G[0];X=(x-r)/u**2;Y=(y-t-s*(x-r))/u**3
    P=(X,Y);R=P;xs=[]
    for i in range(5):
        xx,yy=R;assert yy*yy+(1-b)*xx*yy-b*yy==xx**3-b*xx**2
        xs.append(xx);R=addT(b,R)
    S=sum(xs)-2*b
    assert R==P and len(set(xs))==5 and all(H(x,b,S)==0 for x in xs)
    zs=[x/b for x in xs]
    assert prod(z*(z-1) for z in zs)==1
    Path('sample.json').write_text(json.dumps(dict(b=str(b),s=str(S),z=list(map(str,zs))),indent=2)+'\n')
    parity={0:False};bad=0
    def sextic_fails_mod25(h):
        q={x**6%25 for x in range(25)}
        return not any(sum((n+d*x)**6 for x in h)%25 in q for n,d in [(i,1) for i in range(25)]+[(1,j) for j in range(0,25,5)])
    for line in open(raw):
        n,h=json.loads(line)
        digits=[(n//3**(9-i))%3 for i in range(10)]
        obs=sum(h)%5==0 and sum(v*v for v in h)%5 in (2,3)
        index=sum(1<<j for j,k in enumerate(digits) if k)
        assert index not in parity or parity[index]==obs
        parity[index]=obs;bad+=obs
        ta=sum(digits[i]!=0 for i in (2,3,7,9));tb=sum(digits[i]!=0 for i in (4,5,6,8))
        assert obs==bool(ta%2 and tb%2==0)
        assert all(max(Counter(v%p for v in h).values())==4 for p in [2,3,7])
        if sum(x!=0 for x in digits)<=2:assert obs==sextic_fails_mod25([v%25 for v in h])
    assert len(parity)==1024 and sum(parity.values())==256 and bad==7380
    B1=1<<4;B2=(1<<4)|(1<<2)
    assert not parity[B1] and not parity[B2] and parity[B1^B2]
    images=[]
    for j in range(10):
        n=1<<j
        images.append([1,1] if parity[n] else [0,1] if parity[n^B1] else [1,0] if parity[n^B2] else [0,0])
    print('5-adic obstruction cosets',sum(parity.values()),'of',len(parity),'images',images)
    print('obstructed nonzero ternary combinations modulo overall sign',bad)
    for name in ['scan2500.txt','scan6000.txt']:
        assert [x for x in Path(name).read_text().splitlines() if x.startswith('candidate')]==['candidate 0 1 1']
    assert sum(v**6 for v in [8190,10920,18480,19229,21252,24360,33354])==34781**6
    print('positive exact seven-term control 34781')
    twoprime()
if __name__=='__main__':main(*sys.argv[1:])
