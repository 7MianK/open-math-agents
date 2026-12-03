"""Certify continued-fraction windows using two independent rational endpoints."""
import subprocess,sys
from math import gcd
from sympy import integer_nthroot


def oracle(numer,den,minf,maxf,w):
    p0,p1,q0,q1=0,1,1,0;index=0;out=[]
    while den:
        m,rest=divmod(numer,den);numer,den=den,rest
        if index%2:
            k0=max(1,(minf-p0+p1-1)//p1);k1=min(m,(maxf-p0)//p1)
            choices=(range(k0,k1+1) if w=="all" else sorted(set(range(k0,min(w,k1)+1))|set(range(max(m-w,k0),k1+1))))
            out.extend((p0+k*p1,q0+k*q1,int(k==m)) for k in choices)
        z=p0+m*p1;t=q0+m*q1
        if z>maxf:break
        p0,p1,q0,q1=p1,z,q1,t;index+=1
    return out


def run(bin,abc,lo,hi,w):
    a,b,c=abc;S=a**6+b**6+c**6;scale=2**192
    low,exact=integer_nthroot(S*scale**6,6);assert not exact
    left=oracle(low,scale,lo,hi,w);right=oracle(low+1,scale,lo,hi,w)
    assert left==right
    got=subprocess.run([bin,str(c),str(lo),str(hi),str(w),str(a),str(b),str(c)],capture_output=True,text=True,check=True)
    parsed=[tuple(map(int,l.split())) for l in got.stdout.splitlines()];assert parsed==left,(abc,lo,hi,w)
    assert all(gcd(f,g)==1 and f**6>S*g**6 and lo<=f<=hi for f,g,_ in parsed)
    return len(left)


if __name__=='__main__':
    total=0;count=0
    for abc in [(1,1,2),(1,1,7),(1,1,100),(1,2,3),(2,7,15),(13,21,50),(42,73,100)]:
        for lo,hi,w in [(1,10**3,0),(1,10**7,7),(1400001,10**12,64),(10**8,10**10,2)]:
            total+=run(sys.argv[1],abc,lo,hi,w);count+=1
    # Exact clipping inside and near an exceptionally long first partial quotient.
    a0=7;S=2+7**6;scale=2**192;L=integer_nthroot(S*scale**6,6)[0];m=scale//(L-a0*scale)
    for shift in (-12,-7,-1,0,1,9):
        total+=run(sys.argv[1],(1,1,7),1,(m+shift)*a0+1,7);count+=1
    for abc in [(1,1,2),(1,2,3),(2,7,15),(13,21,50)]:
        total+=run(sys.argv[1],abc,10000,10**7,"all");count+=1
    print('exact dyadic-bracket/euclidean checks',count,'upper fractions matched',total)

    from recover import cube_pairs
    from sympy import factorint
    for f,g,n,d,pair in ((1400129,2,65,1,(1,2)),(1297,2,164634913,5,(44,117))):
        S,rem=divmod(f**6-n,g**6)
        assert rem==0 and gcd(f,g)==1
        scale=1<<192
        lower,exact=integer_nthroot(S*scale**6,6)
        assert not exact
        for bound in [lower,lower+1]:
            assert (f,g,1) in oracle(bound,scale,1,f,0)
        norm=n*d**6
        assert pair in cube_pairs(norm,list(factorint(norm).items()))[1]
        if d>1:
            assert cube_pairs(n,list(factorint(n).items()))[1]==[]
    print('two planted scalar residuals recover the integral pair (1,2) and rational-only pair (44/5,117/5)')
