"""Check the everywhere-local hypothesis directly on the reduced genus-ten curve."""
from pathlib import Path
import json
from verify import prime, M, D, PS

def run():
    # Unit sixth powers in Q_2 and Q_3 are 1 modulo 8 and 9 respectively.
    assert D%8==1 and D%9==1
    assert all((D-pow(877,6,p))%p==0 and 877%p for p in (17,241))
    at_norm={}
    for p in PS:
        # Compute sqrt(-1) by a quartic exponent of any nonsquare.
        a=2
        while pow(a,(p-1)//2,p)==1:a+=1
        i=pow(a,(p-1)//4,p)
        assert (i*i+1)%p==0
        x=877*pow(42,-1,p)*i%p
        assert (x**6+M)%p==0 and 6*x**5%p
        at_norm[p]=[x,1,0]
    good={}
    for p in range(5,401):
        if not prime(p) or D*M%p==0:continue
        sixth={pow(x,6,p):x for x in range(p)}
        for v,t in [(1,0)]+[(v,1) for v in range(p)]:
            x=sixth.get((D*t**6-M*v**6)%p)
            if x is None:continue
            assert any(g%p for g in (6*x**5,6*M*v**5,6*D*t**5))
            good[p]=[x,v,t]
            break
        else:raise AssertionError(p)
    return dict(two=D%8,three=D%9,ramified=[17,241],norm=at_norm,small_good=good,
                genus=10,large_good_minimum=401)

if __name__=='__main__':print(json.dumps(run(),indent=1))
