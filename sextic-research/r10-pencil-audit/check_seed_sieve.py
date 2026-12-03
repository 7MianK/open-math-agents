"""Check splitting-polynomial identities, the predicted rank of the sieve, and sample local counts."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from sympy import Poly, expand, factorint, discriminant, primerange, sqrt, symbols

a,b,U,T = symbols('a b U T')
Q = 6*a**4+15*a**3*b+20*a**2*b**2+15*a*b**3+6*b**4
G = U**3+15*U**2+15*U+33
assert expand((a+b)**6-a**6-b**6-a*b*Q)==0
assert expand((U**2+24*U-33)**2+2112*U-(U+33)*G)==0
assert discriminant(G,U) == -33*96**2
assert expand(6*(T**2+1)**2+15*T*(T**2+1)+8*T**2-Q.subs({a:T,b:1}))==0
d_plus=(-53+5*sqrt(33))/24
d_minus=(-53-5*sqrt(33))/24
assert expand(d_plus*d_minus)==Fraction(31,9)
print('quartic discriminant factors',factorint(discriminant(Q.subs(b,1),a)))

G_d4 = [tuple((sign*i+shift)%4 for i in range(4)) for sign in (-1,1) for shift in range(4)]
dist = Counter()
for perm3 in permutations(range(3)):
    for perm4 in G_d4:
        nfix=sum(i==x for i,x in enumerate(perm4))
        dist[(perm3!=(0,1,2))*(2+nfix)]+=1
assert dist=={0:8,2:25,4:10,6:5}
print('Chebotarev weights and group elements',dict(sorted(dist.items())))
assert Fraction(sum(k*v for k,v in dist.items()),sum(dist.values()))==Fraction(5,2)

def q_value(x,y):
    return 6*(x**4+y**4)+15*x*y*(x*x+y*y)+20*x*x*y*y
def numerator(x):
    return x**6+15*x**4+15*x*x+33

for p in [5,7,13,17,19,23,29]:
    h=sum(q_value(x,1)%p==0 for x in range(p))
    f=sum(numerator(x)%p==0 for x in range(p))
    assert h in (0,2,4) and f in (0,6)
    mod=p*p
    # Count all lifts of projective roots, without iterating over p^4 unrelated pairs.
    count=0
    for i in range(p):
        for j in range(p):
            if not (i or j) or i*j*q_value(i,j)%p:
                continue
            for x in range(i,mod,p):
                for y in range(j,mod,p):
                    if x*y*q_value(x,y)%mod:
                        count+=1
    assert count==(h+2)*p*(p-1)**2
    print('p, roots of f, roots of Q, v_p(P)=1 classes',p,f,h,count)
