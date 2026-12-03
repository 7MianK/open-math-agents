"""Certificate for the stabilizer of the geometric AP branch sextuple and all quotient genera."""
from itertools import permutations, combinations
from sympy import symbols, expand, factor, gcd, discriminant, primerange, Matrix
d,z=symbols('d z')
H=(z-d)**6+z**6+(z+d)**6
H=expand(H)
h=H.subs(z,1)
hess=expand(H.diff(d,2)*H.diff(z,2)-H.diff(d,z)**2)
gcdH=gcd(hess.subs(z,1),hess.diff(d).subs(z,1))
print('Hessian binary octic:',factor(hess))
assert not gcdH.has(d) and hess.subs({d:1,z:0})!=0
for p in primerange(17,10000):
    roots=[r for r in range(p) if (2*r**6+30*r**4+30*r*r+3)%p==0]
    if len(roots)==6:break
assert len(roots)==6 and p>11
def mobius_to_standard(v):
    a,b,c=v
    return Matrix([[b-c,-a*(b-c)],[b-a,-c*(b-a)]])
def act(M,t):
    a,b,e,f=list(map(int,M))
    v=(e*t+f)%p
    return (a*t+b)*pow(v,-1,p)%p if v else None
A=mobius_to_standard(roots[:3])
group=[]
for v in permutations(roots,3):
    B=mobius_to_standard(v).adjugate()*A
    if {act(B,t) for t in roots}==set(roots):
        group.append([act(B,t) for t in roots])
assert len(group)==2
print('prime, roots, and images under all permutations from projectivities:',p,roots,group)
G={(k,j) for k in range(6) for j in range(2)}
def gen(a,b):
    return frozenset(((i*a[0]+j*b[0])%6,(i*a[1]+j*b[1])%2) for i in range(6) for j in range(6))
groups=sorted({gen(a,b) for a in G for b in G},key=lambda H:(len(H),sorted(H)))
for V in groups:
    fixes=sum(6 for k,j in V if (j==0 and k!=0) or (j==1 and k in (0,3)))
    num=18-fixes
    assert num%len(V)==0 and (num//len(V))%2==0
    genus=1+num//(2*len(V))
    print('subgroup',sorted(V),'genus',genus)
