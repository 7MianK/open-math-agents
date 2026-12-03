"""Independent certificate for the everywhere locally soluble T=6 curve with no rational point."""
from math import gcd, isqrt, prod

F,A,B=3779105,3764768,14337
q=202809770895834100170224977
N=59*q
assert A+B==F and 42**6*N==F**6-A**6-B**6
L=2*N
C=38
# A primitive root modulo n proves primality by the Lucas criterion, once
# all prime divisors of n-1 have recursively been certified.
certificate={
    3:(2,{2:1}),5:(2,{2:2}),7:(3,{2:1,3:1}),11:(2,{2:1,5:1}),
    13:(2,{2:2,3:1}),23:(5,{2:1,11:1}),37:(2,{2:2,3:2}),
    41:(6,{2:3,5:1}),47:(5,{2:1,23:1}),59:(2,{2:1,29:1}),29:(2,{2:2,7:1}),
    283:(3,{2:1,3:1,47:1}),593:(3,{2:4,37:1}),641:(3,{2:7,5:1}),
    691:(3,{2:1,3:1,5:1,23:1}),1201:(11,{2:4,3:1,5:2}),
    23773:(5,{2:2,3:1,7:1,283:1}),95093:(2,{2:2,23773:1}),
    4465319:(11,{2:1,11:1,13:2,1201:1}),
    34347233749:(6,{2:2,3:1,641:1,4465319:1}),
    q:(17,{2:4,3:1,7:1,11:1,41:1,593:1,691:1,95093:1,34347233749:1})}
primes={2}
for n,(g,factors) in sorted(certificate.items()):
    assert set(factors)<=primes and prod(p**e for p,e in factors.items())==n-1
    assert pow(g,n-1,n)==1 and all(gcd(pow(g,(n-1)//p,n)-1,n)==1 for p in factors)
    primes.add(n)
x,y=14161181518375,244449375852
assert q==x*x+38*y*y and y%q and pow(x*pow(y,-1,q),2,q)==-38%q
for p,root in ((3,1),(7,2),(13,1),(59,27)):
    assert (root**2+C)%p==0 and root%p
for p,root in ((5,1),(19,5)):
    assert (root**2-L)%p==0 and root%p
assert (L-C-5**2)%11==0
assert (19*pow(59*q,-1,8))%8==1
forms=[]
for a in range(1,isqrt(152//3)+1):
    for b in range(-a,a+1):
        den=4*a
        if (b*b+152)%den: continue
        c=(b*b+152)//den
        if a<=c and (abs(b)!=a and a!=c or b>=0) and gcd(gcd(a,b),c)==1:
            forms.append((a,b,c))
assert forms==[(1,0,38),(2,0,19),(3,-2,13),(3,2,13),(6,-4,7),(6,4,7)]
for a,_,c in forms[:2]:
    assert all(a*u*u+c*v*v!=59 for u in range(isqrt(59//a)+1) for v in range(isqrt(59//c)+1))
print('Verified N=59q, Lucas primality certificates, q principal, all exceptional local places,')
print('six reduced discriminant -152 forms, and the nonzero 3-component at 59.')
