from fractions import Fraction as R
from math import comb,factorial
from uniform import cfg
import json
def binom(x,n):
    out=R(1)
    for j in range(n):out=out*(x-j)/(j+1)
    return out
def evaluate(q):
    M,d,b,c,K,Q,E=cfg(q);a=R(1,3);old=None
    for n in range(41):
        D=1;u=factorial(n)
        while u%3==0:D*=3;u//=3
        if d==1:D*=3**n
        pp,qq=[[(-1)**j*binom(n+sg*a,j)*comb(2*n-j,n) for j in range(n+1)] for sg in (1,-1)]
        p,t=[D*M**n*sum(val*R(-d,M)**j for j,val in enumerate(poly)) for poly in (pp,qq)]
        assert p.denominator==t.denominator==1 and 0<t<=Q**n
        err=R(1,E**n)
        assert (p-err)**3<t**3*R(M+d,M)<(p+err)**3
        if old:assert p*old[1]!=t*old[0]
        old=p,t
        # Check the full exact contact order, including leading coefficient.
        u=factorial(2*n+1)
        lc=-a
        for j in range(1,n+1):lc*=j*j-a*a
        for l in range(2*n+2):
            cc=sum(qq[j]*binom(a,l-j)*(-1)**(l-j) for j in range(min(n,l)+1))-(pp[l] if l<=n else 0)
            assert cc==(lc/u if l==2*n+1 else 0)
    return q
if __name__=='__main__':print(json.dumps(dict(parameters=[evaluate(q) for q in (2,65,4097)],orders=[0,40])))
