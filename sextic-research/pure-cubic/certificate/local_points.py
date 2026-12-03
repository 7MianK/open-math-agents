"""Projective local certificates for the two diagonal sextics."""
from math import gcd,isqrt
def small_primes(n):
    return [x for x in range(2,n+1) if all(x%q for q in range(2,isqrt(x)+1))]
def check(a,b,f,nprimes,sprimes):
    s=a**6+b**6
    n=f**6-s
    for value, primes in [(s,sprimes),(n,nprimes)]:
        for p in primes:
            assert value%p==0
            while value%p==0:value//=p
        assert value==1
    for p in sprimes:
        modulus={2:8,3:9}.get(p,p)
        assert gcd(f,p)==1 and n%modulus==pow(f,6,modulus)
    for p in nprimes:
        assert n%p==0 and p%4==1 and (s-pow(f,6,p))%p==0 and f%p
    pset=small_primes(397)
    for p in pset:
        assert (n*s*6%p==0)==(p in sprimes+nprimes)
        if p in sprimes+nprimes:continue
        sixth={pow(x,6,p) for x in range(p)}
        assert any((n-s*w)%p in sixth for w in sixth) or (-s)%p in sixth
    print((a,b,f),"all bad places checked;",sum(p not in sprimes+nprimes for p in pset),"small good places")
check(126,252,271,[73,317,5877540941],[2,3,5,7,13])
check(42,168,877,[37,733,853,19666241317],[2,3,7,17,241])
