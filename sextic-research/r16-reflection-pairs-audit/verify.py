"""Finite confirmation of the local classification and the smooth seven-adic lift."""
from itertools import product
from pathlib import Path
import json

def G(a,b,r):
    return a**6+15*r*a**4*b**2+15*r**2*a**2*b**4+r**3*b**6

def H(a,b,r):
    return 5*a**4*b**2+10*r*a**2*b**4+r**2*b**6

r=-1;c=1;d=3;e=7
def values(a,b):
    return 2*(G(a,b,r)+G(c,d,r))+e**6, H(a,b,r)+H(c,d,r)

def jacobian(a,b):
    return (2*(6*a**5+60*r*a**3*b*b+30*r*r*a*b**4),
            2*(30*r*a**4*b+60*r*r*a*a*b**3+6*r**3*b**5),
            20*a**3*b*b+20*r*a*b**4,
            10*a**4*b+40*r*a*a*b**3+6*r*r*b**5)

a,b=1,2
assert all(v%7==0 for v in values(a,b))
J=jacobian(a,b)
assert tuple(v%7 for v in J)==(2,1,5,4)
M=7;lift=[]
for _ in range(5):
    s,t=values(a,b)
    assert s%M==t%M==0
    dd=(60*(a*a*b**4+c*c*d**4)+12*r*(b**6+d**6))%M
    lift.append([M,a,b,dd])
    A,B,C,D=jacobian(a,b);inv=pow(A*D-B*C,-1,7)
    da=(-(s//M)*D+(t//M)*B)*inv%7
    db=((s//M)*C-(t//M)*A)*inv%7
    a+=M*da;b+=M*db;M*=7
assert lift[1]==[49,36,23,21]
profiles={}
for a,b in product(range(7),repeat=2):
    t=(b*pow(a,-1,7))**2%7 if a else ('b' if b else 'zero')
    label='a' if t==0 else str(t)
    out=(G(a,b,-1)%7,H(a,b,-1)%7)
    assert profiles.setdefault(label,out)==out
assert profiles=={'zero':(0,0),'a':(1,0),'b':(6,1),'1':(0,3),'2':(2,6),'4':(5,1)}
obj={'mod_7_profiles':profiles,'lift_modulus_a_b_second_derivative':lift}
Path(__file__).with_name('verified.json').write_text(json.dumps(obj,indent=1)+'\n')
print(obj)
