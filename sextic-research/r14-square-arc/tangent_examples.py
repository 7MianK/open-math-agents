"""Exact specializations and search for degenerating curves in the tangent family."""
from fractions import Fraction as Q
from math import gcd,isqrt
from flint import fmpq,fmpq_poly
from tangent_parameters import branch,exceptional

def rational_sqrt(q):
    if q<0:return None
    a,b=isqrt(q.numerator),isqrt(q.denominator)
    return Q(a,b) if a*a==q.numerator and b*b==q.denominator else None

def univariate(f, coordinate, mm, kk=None):
    deg=f.degrees()[coordinate]
    coeff=[fmpq(0) for _ in range(deg+1)]
    for mon, value in f.to_dict().items():
        power=fmpq(mm.numerator,mm.denominator)**mon[3]
        if kk is not None:power*=fmpq(kk.numerator,kk.denominator)**mon[2]
        coeff[mon[coordinate]]+=value*power
    return fmpq_poly(coeff)

def check_model(r,d):
    m=1-r**-2+r**-4
    k=r**4*(1+r*r)/d**2
    B=univariate(branch,0,m,k)
    assert B.degree()==14 and B.gcd(B.derivative()).degree()==0
    print("genus 6, r d residual gcd degree:",r,d,0)
def main(bound):
    for r,d in [(Q(1,3),Q(8,9)),(Q(2,3),Q(1,9))]:
        check_model(r,d)
        assert rational_sqrt(1-r**4-d*d)>0
    number=eligible=0
    for b in range(2,bound+1):
        for a in range(1,b):
            if gcd(a,b)!=1:continue
            number+=1
            r=Q(a,b);m=1-r**-2+r**-4
            for f,exp in exceptional:
                fk=univariate(f,2,m)
                for g,_ in fk.factor()[1]:
                    if g.degree()!=1:continue
                    k=Q(str(-g[0]/g[1]))
                    if k<=0:continue
                    d2=r**4*(1+r*r)/k
                    if not 0<d2<1-r**4:continue
                    d=rational_sqrt(d2)
                    u=rational_sqrt(1-r**4-d2)
                    eligible+=1
                    print("rational degeneration parameter:",r,k,d2,d,u,flush=True)
    print("coprime 0<r<1 with H(r)<=",bound,number)
    print("positive rational degeneration k compatible with strict leading real bounds",eligible)
if __name__=="__main__":
    import sys
    main(int(sys.argv[1]) if len(sys.argv)>1 else 30)
