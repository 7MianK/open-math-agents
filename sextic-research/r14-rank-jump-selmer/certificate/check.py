"""Imaginary quadratic norm obstruction for the diagonal sextic attached to (42,168,877)."""
from itertools import product
from math import gcd, isqrt, prod

D = 4097
# (p,e,a,b) with a^2+D*b^2=p^e and e=1 mod 3.
GENERATORS = {
    3:(16,2464,95),
    19:(16,-10563226912,207769311),
    37:(16,3481799274271,-7237147680),
    73:(4,1232,-81),
    109:(16,19259886601818847,79796170941984),
    733:(16,-76243935674478089098591,-525578091053801321760),
    853:(4,-452327,-8904),
    19666241317:(4,-344683285437441164743,2740841835917800776),
    677:(16,-26611873774162410988769,549933908292411588960),
    600703:(16,-6622889507102829947300490570356638419880756928,-243832238169274242500488031427481402406413311),
    2349815863:(16,-918748244370490249736148681819684993425040403652547240136562667362230976768,-2207034386628754999734950886184374899728797426087807009645091593327190719),
}

def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))

def reduced_forms(d):
    disc=-4*d
    for a in range(1,isqrt((-disc)//3)+1):
        for b in range(-a,a+1):
            c,r=divmod(b*b-disc,4*a)
            if r or a>c or (a==c or abs(b)==a) and b<0:continue
            if gcd(gcd(a,c),b)==1:yield a,b,c

def character_classes(primes, check, planted=None):
    choices=list(product((1,-1), repeat=len(primes)))
    if planted:
        u,v,z=planted
        assert gcd(u,v)==1 and u**6+D*v**6==prod(primes)*z**6
        # At each split prime, select the generator vanishing alongside u^3+v^3*sqrt(-D).
        plant=[]
        for p in primes:
            _,a,b=GENERATORS[p]
            root=-pow(u,3,p)*pow(v**3,-1,p)%p
            signs=[s for s in (1,-1) if (a+s*b*root)%p==0]
            assert len(signs)==1
            plant.append(signs[0])
        planted_class=tuple(plant)
    counts=[len(choices)]
    for p in check:
        i=primes.index(p)
        _,a,b=GENERATORS[p]
        keep=[]
        for signs in choices:
            # Nonvanishing embedding for g_i=a+s*b*sqrt(-D).
            w=a*pow(signs[i]*b,-1,p)%p
            assert (w*w+D)%p==0
            unit=prod(a_j+s*b_j*w for s,(_,a_j,b_j) in zip(signs,(GENERATORS[q] for q in primes)))%p
            assert unit!=0
            if pow(unit*pow(2,-1,p)%p,(p-1)//gcd(3,p-1),p)==1:
                keep.append(signs)
        choices=keep
        counts.append(len(choices))
        if planted:assert planted_class in choices
    return counts

def main():
    assert D==17*241 and prime(17) and prime(241) and (-D)%4==3
    forms=list(reduced_forms(D))
    assert len(forms)==32
    for p,(e,a,b) in GENERATORS.items():
        assert prime(p) and gcd(2*D,p)==1 and p%2 and gcd(a*b,p)==1
        assert e%3==1 and a*a+D*b*b==p**e
    ps=[37,733,853,19666241317]
    T=877**6-42**6-168**6
    assert 42**6+168**6==4097*42**6 and T==prod(ps)
    c=character_classes(ps,[37,733])
    assert c==[16,8,0]
    print('class number',len(forms),'T',T,'directions after 37,733',c)
    for ps,point in [([3,19,37,73,109],(1,4,1)),([37,677,600703,2349815863],(7134,8605,19))]:
        c=character_classes(ps,ps,point)
        print('planted',point,'directions',c)
if __name__=='__main__':main()
