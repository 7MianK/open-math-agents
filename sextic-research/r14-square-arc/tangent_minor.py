"""Exact 13 by 13 minor excluding a second branch collision on the triple factor."""
from fractions import Fraction
from functools import reduce
from tangent_parameters import branch, exceptional, ring, rational_zeros

def coefficients(f, var):
    coefficients=[{} for _ in range(f.degrees()[var]+1)]
    for key,value in f.to_dict().items():
        monomial=list(key)
        n=monomial[var]
        monomial[var]=0
        coefficients[n][tuple(monomial)]=value
    return list(map(ring.from_dict,coefficients))

def bezout_minor():
    f=coefficients(branch,0)
    g=coefficients(branch.derivative(0),0)+[ring.constant(0)]
    n=len(f)-1
    B=[[ring.constant(0) for _ in range(n)] for _ in range(n)]
    # Expand [f(X)g(Y)-f(Y)g(X)]/(X-Y) in the two power bases.
    for i in range(n+1):
        for j in range(i):
            s=f[i]*g[j]-f[j]*g[i]
            for a in range(i-j):
                B[i-1-a][j+a]+=s
    B=[row[:-1] for row in B[:-1]]
    prev=ring.constant(1)
    for i in range(len(B)-1):
        current=B[i][i]
        assert current
        for j in range(i+1,len(B)):
            for h in range(i+1,len(B)):
                B[j][h]=(B[j][h]*current-B[j][i]*B[i][h])//prev
        prev=current
    return B[-1][-1]

def compress(f):
    # Keep m-content separately and replace k^3 by a variable after
    # removing a pure k power, since only k nonzero is being tested.
    terms=f.to_dict()
    offset=min(key[2] for key in terms)
    short={}
    for (a,b,c,i),value in terms.items():
        assert (c-offset)%3==0
        short[a,b,(c-offset)//3,i]=value
    h=ring.from_dict(short)
    content=reduce(lambda a,b:a.gcd(b),coefficients(h,2))
    roots=rational_zeros(content)
    print("stripped k exponent",offset,"rational roots of m-content",*roots)
    assert set(roots)<={Fraction(0),Fraction(3,4),Fraction(3)}
    return h//content

def main():
    mult=[f for f,e in exceptional if e==3][0]
    minor=bezout_minor()
    print("minor degrees in k,m and number of coefficients",*minor.degrees()[2:],len(minor))
    resultant=compress(mult).resultant(compress(minor),2)
    assert resultant.degrees()[3]==452
    roots=rational_zeros(resultant)
    assert set(roots)=={Fraction(0),Fraction(3,4),Fraction(3)}
    print("resultant degree in m",resultant.degrees()[3],"rational roots",*roots)

if __name__=="__main__":
    main()
