"""Independent direct recovery, a synthetic nondegenerate sieve witness, and elliptic map checks."""
from fractions import Fraction as Q
from math import gcd,isqrt
from sympy import symbols,expand,discriminant
from slopes import local_table

def root(q):
    q=Q(q)
    if q<0:return
    x=isqrt(q.numerator);y=isqrt(q.denominator)
    if x*x==q.numerator and y*y==q.denominator:return Q(x,y)

def restore(d,n):
    if d<=0:return None
    h=root(Q(4*n-d**3,3*d))
    if h is None:return None
    return root((h+d)/2),root((h-d)/2)

# With 2 replaced by lambda, one obtains a planted six-coordinate scalar check.
def known(f,a,b,e,c,lam):
    d=b*b+e*e-c*c;n=b**6+e**6+lam*c**6
    assert f*f-a*a==d and f**6-a**6==n and restore(d,n)==(f,a)
    for m in [16,27,7,13,19,31,17,37,43,11,23,29,41,47,53,59,61,67,73,79,83,97]:
        residues={(x*x%m,x**6%m) for x in range(m)}
        allowed={((u-v)%m,(uu-vv)%m) for u,uu in residues for v,vv in residues}
        assert d%m==0 or (d%m,n%m) in allowed
    nt=f*f+c*c;A=a*a;B=b*b;E=e*e
    k=(nt-A)*(nt-B)*(nt-E);assert nt==A+B+E
    x=Q(4*k,A-nt);y=Q(4*k*(B-E),A-nt)
    assert y*y==x**3+(2*nt*x+4*k)**2
    for A,B,E in [(A,B,E),(E,A,B),(B,E,A)]:
        xx=nt*(nt-A); yy=xx**2*B*E
        assert yy==xx*(xx**2-nt**2*xx+nt*k)

known(4,2,2,3,1,3239)
assert restore(128,Q(129,2)**6-Q(127,2)**6)==(Q(129,2),Q(127,2))

f,a,b,e,c=symbols('f a b e c')
n,k,w,x=symbols('n k w x')
z=discriminant(n*x**3-n*n*x**2+(k+w)*x-n*w,x)
A=-4*n;B=-12*k*n-8*n**4;C=-12*k*k*n+20*k*n**4-4*n**7;D=n*k*k*(n**3-4*k)
assert expand(z-A*w**3-B*w**2-C*w-D)==0
for h in [60]:
    ct=0
    for b in range(1,h+1):
        for e in range(b,h+1):
            for c in range(1,h+1):
                if gcd(b,gcd(e,c))!=1:continue
                d=b*b+e*e-c*c
                if d<=0:continue
                ct+=1;res=restore(d,b**6+e**6+2*c**6)
                assert res is None or None in res or res[1]==0
    print('independent exact recovery, positive D primitive rows',ct,'height',h)
print('integral and half-integral recovery, all 22 relaxed local controls, elliptic maps, cubic discriminant passed')
# Plant a nonintegral squared-coordinate triple with integral first and third power sums.
# The two polar coordinates cancel through high enough order at 5.
from sympy import sqrt_mod,factorint,primerange
from squareclasses import patterns,field
base=int(sqrt_mod(-1,5**6))
s=base+5**6*((-base*pow(5**6,-1,84))%84)
if (1+s*s)%5**7==0:s+=84*5**6
assert s%84==0 and (1+s*s)%5**6==0 and (1+s*s)%5**7
abc=[Q(1),Q(84,5),Q(84*s,5)]
N=sum(r*r for r in abc);m=sum(r**6 for r in abc)
U=[N-r*r for r in abc];K=U[0]*U[1]*U[2]
assert all(t.denominator==1 for t in (N,m,K)) and K.numerator%5
N,m,K=map(int,(N,m,K))
def label(x):
    fs=factorint(x.numerator*x.denominator)
    from math import prod
    return prod(p for p,e in fs.items() if e%2)
ds=[label(u) for u in U]
assert all(K%d==0 and d%8==1 and d%3==1 and d%7 in (1,2,4) for d in ds)
for p in primerange(5,401):
    if K%p==0:continue
    qr,_=field(p)
    assert sum(d%p not in qr for d in ds) in patterns(p,N,K,m)
print('genuine pole at 5 included, planted rational triple',*abc,'retains all three squareclasses through prime 397')
