from fractions import Fraction
from math import gcd,isqrt
from transfer import ROOT,sec,norm
import json

def run():
    cases=[]
    # All three placements of the small coefficient, actual global two-sixth sources when convenient.
    for a,b in [(Fraction(3,11),Fraction(6,11)),(Fraction(1,3),Fraction(2,3)),(Fraction(1,730),Fraction(3,730))]:
        s=Fraction(a**6+b**6);assert 0<s<1
        A,B=s.numerator,s.denominator;cf=(B,A,A-B)
        P0=(1,-1,1);P1=sec(P0,P0,cf);v=P0;seq=[]
        for n in range(5):
            assert norm(v,3)==(1,2,1)
            seq.append(norm(v,3));v=sec(P0,sec(P1,v,cf),cf)
        cases.append([str(s),seq])
    # Positive diagonal check outside the two-sixth hypothesis, first tangent lifts.
    s=Fraction(7,41);cf=[41,7,-34];P=sec((1,-1,1),(1,-1,1),cf)
    assert P==(9,25,16) and 41*3**6+7*5**6==34*4**6
    assert s.denominator%3 and (s.numerator*pow(s.denominator,-1,9))%9 not in (1,2)
    return dict(seeds=cases,positive_control=dict(s=str(s),point=P))
if __name__=='__main__':print(json.dumps(run()))
