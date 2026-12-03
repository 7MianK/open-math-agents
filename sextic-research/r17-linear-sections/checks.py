"""Check the local congruences, smooth examples, and an 18-term non-smooth control."""
from itertools import product,combinations_with_replacement
from math import comb
import json
from sympy import Poly, symbols
x=symbols('x')
def multiply(v,w):
    a,b=v;c,d=w
    return a*c-b*d,a*d+b*c
def power(v,k):
    s=(1,0)
    for i in range(k):
        s=multiply(s,v)
    return s

def main():
    count=0
    for a,b in product(range(9),repeat=2):
        true=int(a%3!=0 or b%3!=0)
        z=(a,b)
        real=multiply(power(z,5),(a,-b))[0]
        assert real%9==true
        assert real==a**6+b**6-5*a*a*b*b*(a*a+b*b)
        for r in (3,-3):
            real6=sum(comb(6,2*j)*a**(6-2*j)*b**(2*j)*r**j for j in range(4))
            assert real6%9==int(a%3!=0)
        count+=true
    assert {pow(a,6,9) for a in range(9) if a%3}=={1}
    # None of these rational lines has a common zero, including at infinity.
    pairs=[(1,0),(0,1),(1,1),(1,-1),(2,1)]
    basic=[Poly((a*x+b)**6,x) for a,b in pairs]
    tested=0
    for n in range(2,9):
        for row in combinations_with_replacement(range(len(pairs)),n):
            if len(set(row))<2:continue
            p=sum((basic[i] for i in row),Poly(0,x))
            assert p.degree()==6 and p.gcd(p.diff()).degree()==0
            tested+=1
    control=8*basic[0]+8*basic[1]+basic[2]+basic[3]
    assert control==Poly(10*(x*x+1)**3,x)
    assert control.gcd(control.diff()).degree()==4
    print(json.dumps(dict(gaussian_residues=81,gaussian_units=count,
             ramified_residue_checks=162,rank_two_line_controls=tested,
             eighteen_term_control_gcd_degree=4),indent=2))
if __name__=='__main__':main()
