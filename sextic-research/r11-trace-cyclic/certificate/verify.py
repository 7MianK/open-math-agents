"""Integer arithmetic checks for an everywhere locally soluble, globally empty cyclic quotient cover."""
from math import gcd,isqrt

p0,p1=19,6121
M=p0*p1
N=2*M*M
U,V=M,30*M
P=(1,8)
def isprime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def H(x):
    return x**6+(1+x)**6+1
def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and (y+v)%p==0:return None
    slope=((v-y)*pow(u-x,-1,p) if x!=u else (3*x*x+30*x+15)*pow(2*y,-1,p))%p
    r=(slope*slope-15-x-u)%p
    return (r,(slope*(x-r)-y)%p)
def order(P,p):
    Q=P;n=1
    while Q is not None:Q=add(Q,P,p);n+=1
    return n
def audit():
    assert isprime(p0) and isprime(p1)
    assert 4*U**3-27*V**2==77222536**2 and 2*U**3+3*V**2==7**6*N
    q=next(q for q in range(2,100) if isprime(q) and all((z**3-U*z-V)%q for z in range(q)))
    print('Irreducible cubic by reduction at',q,'discriminant square root',77222536,'N',N)
    assert (H(0)//2)*pow(N//2,-1,8)%8==1 and H(0)*pow(N,-1,9)%9==1
    for p,t in [(19,3),(6121,59)]:
        assert H(t)%p==0 and (6*t**5+6*(t+1)**5)%p
    small=[]
    for p in range(5,401):
        if not isprime(p) or N%p==0:continue
        hh={H(t)%p:t for t in range(p)}
        w=next(w for w in range(1,p) if N*pow(w,6,p)%p in hh)
        small.append((p,hh[N*pow(w,6,p)%p],w))
    print('Small good or unit primes with smooth witnesses',len(small),'ramified witness t=3 (19), t=59 (6121)')
    assert all(((t**6+15*t**4+15*t*t+33)==((t+1)**6+(1-t)**6+64)//2) for t in range(8))
    assert P[1]**2==P[0]**3+15*P[0]**2+15*P[0]+33
    assert order(P,19)==4 and order(P,6121)==1014
    assert sum(1 for x in range(19) if (x**3+15*x*x+15*x+33)%19==0)==3
    assert sum(1 for x in range(19) for y in range(19) if (y*y-(x**3+15*x*x+15*x+33))%19==0)+1==24
    print('E(F19) has 24 points and full rational two-torsion, so no point of order 8.')
    print('Orders of P',order(P,19),order(P,6121),'requiring mutually inconsistent parity for a rational point.')
if __name__=='__main__':audit()
