from split import *
from math import lcm,prod
from sympy import factorint
from fractions import Fraction as F

def control(x,y,z,w,p,ram=False):
    assert (x**6+y**6+z**6)%w**6==0;n=(x**6+y**6+z**6)//w**6
    t=F(x**3+y**3,z**3);v=t.denominator*F(x**3-y**3,z**3);a,b=t.numerator,t.denominator
    c=a*a+2*b*b
    assert (b*c)%p and (n%p==0)==ram
    # Using d=c and h=1 is a valid quadratic presentation, independent of a squarefree basis.
    g,j,D=v.numerator,v.denominator,v.denominator
    r,opts=symbols(a,b,c,p,ram,n)
    expected=actual_signature(g,j,D,c,r,p);assert expected in opts
    return dict(x=x,y=y,z=z,w=w,N=n,p=p,ramified=ram,signature=expected)

def cases():
    # A pole of V although a/b is integral and c is a local unit.
    for k in range(1,13):
        p=13;x=1;y=k*p**3-1;z=p;t=F(x**3+y**3,z**3)
        if pow(-(t.numerator**2+2*t.denominator**2)%p,(p-1)//2,p)==1:yield control(x,y,z,1,p);break
    # Nonunit numerator in one split component at a good prime, whilst W=w/z vanishes modulo p.
    p=19;x=1;found=False
    for y in range(1,p):
        for z in range(1,p):
            if (1+y**6+z**6)%p or y**3%p==1:continue
            for e in range(1,6):
                q=1+y**6+z**6
                z+=p**e*(-(q//(p**e))*pow(6*z**5,-1,p)%p)
            for z0 in [z,z+p**6]:
                if not (1+y**6+z0**6)%p**7:continue
                yield control(x,y,z0,p,p);found=True;break
            if found:break
        if found:break
    assert found
    # A true ramified norm point at the final prime 103.
    p=103;found=False
    for y in range(1,p):
        for z in range(1,p):
            if (1+y**6+z**6)%p or (1+y**6+z**6)%(p*p)==0 or y**3%p==1:continue
            yield control(1,y,z,1,p,True);found=True;break
        if found:break
    assert found
if __name__=='__main__':
    for item in cases():print(json.dumps(item,separators=(',',':')))
