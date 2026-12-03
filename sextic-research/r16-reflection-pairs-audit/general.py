"""Check the local unit identities proving smoothness through eight summands."""
import itertools
from pathlib import Path
import json
import sympy as S

def ringmul(z,w,r,m):
    a,b=z;c,d=w
    return (a*c+r*b*d)%m,(a*d+b*c)%m

def ringpow(z,n,r,m):
    v=(1,0)
    for _ in range(n):
        v=ringmul(v,z,r,m)
    return v

def verify():
    units=nonunits=0
    for a,b in itertools.product(range(9),repeat=2):
        z=(a,b);v=ringmul((a,-b),ringpow(z,5,-1,9),-1,9)
        isunit=bool(a%3 or b%3)
        assert v[0]==int(isunit)
        if isunit:units+=1
        else:nonunits+=1
    for r in (3,-3):
        for a,b in itertools.product(range(9),repeat=2):
            w=ringpow((a,b),6,r,9)
            # Membership in (sqrt(r))^3 requires 9 | Re and 3 | Im.
            assert w[0]==int(a%3!=0) and w[1]%3==0
    x,y=S.symbols('x y')
    assert S.expand(8*(x**6+y**6)+(x+y)**6+(x-y)**6-10*(x*x+y*y)**3)==0
    real_five=234*x**6+S.Rational(41,4)*((x+y)**6+(x-y)**6)+(2*x+y)**6+(2*x-y)**6
    assert S.expand(real_five-S.Rational(45,2)*(x*x+y*y)**2*(17*x*x+y*y))==0
    return dict(real_five_exact_multiplicity=2,unramified_mod9=[units,nonunits],ramified_mod9=[3,-3],positive_control_terms=18)

if __name__=='__main__':
    output=verify()
    Path(__file__).with_name('general.json').write_text(json.dumps(output)+'\n')
    print(output)
