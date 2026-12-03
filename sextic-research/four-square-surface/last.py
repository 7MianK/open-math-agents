"""Independent full-width class sieve on 2E^3+h(2U^2+T) for the last seed."""
from itertools import product
from math import gcd,prod
from sympy import primerange

T=1083
h=57
S=13**6+17**6+25**6
D=T**3-4*S
C=T**3-S
prime_support=(2,3,5,19,2370917)
assert D==3*5**2*2370917 and h==3*19 and h*h==3*T

def images_at_prime(p):
    cubes=[i**3%p for i in range(p)]
    sixth_to_cubes={}
    for e3 in cubes:sixth_to_cubes.setdefault(e3*e3%p,set()).add(e3)
    squares={i*i%p for i in range(p)}
    sixth={x*x%p for x in cubes if x}
    # Label units by their coset in F_p^*/(F_p^*)^6 without a character formula.
    labels=[None]*p
    for n in range(1,p):
        if labels[n] is None:
            for u in sixth:labels[n*u%p]=n
    valid=set()
    for u in range(p):
        v=u*u%p
        if (v+T)%p in squares:
            for e3 in sixth_to_cubes.get((h*h*v*(v+T)+C)%p,()):
                B=(2*e3+h*(2*v+T))%p
                assert B
                valid.add(labels[B])
    # All leading UNIT residues in the pole chart. In the canceling branch
    # use the other conjugate and their known product D.
    for u0 in range(1,p):
        sq=u0*u0%p
        for e03 in sixth_to_cubes.get(h*h*sq*sq%p,()):
            b0=(2*e03+2*h*sq)%p
            if not b0:
                a0=(2*e03-2*h*sq)%p
                assert a0
                b0=D*pow(a0,-1,p)%p
            valid.add(labels[b0])
    return labels,valid

def main():
    classes=[prod(p**v for p,v in zip(prime_support,ex)) for ex in product(range(6),repeat=5)]
    print('Relaxed positive classes:',len(classes))
    for p in primerange(3,1001):
        if p in prime_support:continue
        ids,ok=images_at_prime(p);classes=[d for d in classes if ids[d%p] in ok]
    print('Survivors of unramified local checks:',classes)
    assert len(classes)==4
    # Because D has valuation 1 at this prime, an integral point has B
    # valuation 0 or 1. At a pole, one conjugate has valuation 2v_p(U)=
    # 3v_p(E), i.e. a multiple of 6, and the valuations add to 1.
    p=2370917
    def val(d):
        v=0
        while not d%p:v+=1;d//=p
        return v
    classes=[d for d in classes if val(d) in (0,1)]
    assert sorted(classes)==[740772,19514543643600]
    print('Final certified classes:',sorted(classes))
    return classes
if __name__=='__main__':main()
