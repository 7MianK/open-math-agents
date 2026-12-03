"""Verify unit sixth powers in the degree-one, -two and -three residue factors."""
from math import gcd,isqrt
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
N=16829761372931924273
G=[615647778528778658,343943789306256911,11551489899071508]
F=[12,60,30,1]

def clean(v,p):
    v=[t%p for t in v]
    while v and not v[-1]:v.pop()
    return v

def rem(a,b,p):
    a=clean(a,p); inv=pow(b[-1],-1,p)
    while len(a)>=len(b):
        c=a[-1]*inv%p;off=len(a)-len(b)
        for j,x in enumerate(b):a[off+j]-=c*x
        a=clean(a,p)
    return a

def monic_gcd(a,b,p):
    while b:a,b=b,rem(a,b,p)
    inv=pow(a[-1],-1,p)
    return [(t*inv)%p for t in a]

def mul(a,b,f,p):
    if not a or not b:return []
    v=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):v[i+j]+=x*y
    return rem(v,f,p)

def power(a,k,f,p):
    b=[1]
    while k:
        if k%2:b=mul(b,a,f,p)
        a=mul(a,a,f,p); k//=2
    return b

def split_factors(p):
    xp=power([0,1],p,F,p)+[0,0];xp[1]-=1
    lin=monic_gcd(F,clean(xp,p),p)
    if len(lin)==4:return [(1,F)]
    if len(lin)==1:return [(3,F)]
    assert len(lin)==2
    a=lin[0]; quad=[(60-a*(30-a))%p,(30-a)%p,1]
    assert (quad[0]*a-12)%p==0
    return [(1,lin),(2,quad)]

def verify_good(p,t,h):
    d,z=(1,0) if t==-1 else (t,1)
    num=[2*d*d,-z*z]; den=[x*h*h for x in G]
    for f,modulus in split_factors(p):
        k=(p**f-1)//gcd(6,p**f-1)
        a=power(num,k,modulus,p); b=power(den,k,modulus,p)
        assert a==b and a,(p,t,h)
    h6=2*d**6+30*d**4*z*z+30*d*d*z**4+3*z**6
    assert pow(h6*pow(N,-1,p)%p,(p-1)//gcd(p-1,6),p)==1

def check():
    rows=[json.loads(v)for v in (HERE/'local-109.jsonl').read_text().splitlines()]
    expected={p for p in range(5,47525)if all(p%q for q in range(2,isqrt(p)+1)) and p!=3391}
    assert {r[1]for r in rows}==expected and len(rows)==len(expected)
    missing=set()
    for r in rows:
        if r[0]=='missing':missing.add(r[1])
        else:verify_good(*r[1:])
    assert missing=={17,19,43,313}
    print(f'{len(expected)-len(missing)} unramified unit witnesses, four simple-branch places checked separately')
if __name__=='__main__':check()
