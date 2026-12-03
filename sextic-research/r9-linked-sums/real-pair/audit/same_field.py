"""Plant an exact solution while preserving the real field, the support and all 384 classes."""
from verify import *
from mpmath import mp

def times(x,y):
    a,b=x;c,d=y
    return a*c+S*b*d,a*d+b*c

def prove_cube(known,basis,weights):
    product=(1,0)
    for base,e in zip(basis,weights):
        for _ in range(e):product=times(product,base)
    u,v=product
    a,b=times(known,(u,-v));t=u*u-S*v*v
    common=gcd(gcd(a,b),t)
    a//=common;b//=common;t//=common
    A,B=a*t*t,b*t*t
    bits=max(abs(A).bit_length(),abs(B).bit_length()+S.bit_length())+256
    # Real approximations produce candidate coefficients; exact integer equality decides.
    with mp.workprec(2*bits):
        root=mp.sqrt(S)
        vals=[mp.mpf(A)+sign*B*root for sign in (1,-1)]
        u,v=[mp.sign(x)*mp.root(abs(x),3) for x in vals]
        x,y=int(mp.nint((u+v)/2)),int(mp.nint((u-v)/(2*root)))
    assert times(times((x,y),(x,y)),(x,y))==(A,B)
    return max(abs(x).bit_length(),abs(y).bit_length(),abs(t).bit_length())

def run():
    f=4853
    assert f**6-S==-D
    original=(f**3,1)
    rows={p:(a,b) for p,a,b in map(json.loads,(HERE/'representatives.jsonl').read_text().splitlines())}
    basis,classes=make_cases(PS,ES,rows)
    active=set(range(len(classes)))
    for p in PS:
        for t in roots(S,p):
            target=unit_power(original,S,p,t)[0]%3
            vals=[unit_power(v,S,p,t)[0]%3 for v in basis]
            active={i for i in active if sum(v*w for v,w in zip(classes[i],vals))%3==target}
    assert len(active)==3
    for t in roots(S,61):
        sym=code(unit_power(original,S,61,t)[1],61)
        chars=[code(unit_power(v,S,61,t)[1],61) for v in basis]
        active={i for i in active if sum(u*v for u,v in zip(classes[i],chars))%3==sym}
    assert len(active)==1
    i=next(iter(active))
    bits=prove_cube(original,basis,classes[i])
    for p in (7,19,31,271,13,61,277,7537,6060928669):
        assert i in mask(S,-D,basis,classes,p)
    print('r=4853, t=1 on r^6=S-D*t^6; same field and support, same 384 classes.')
    print('Valuations isolate one orientation; character at 61 selects class',i,'with vector',classes[i])
    print('The selected class passes all nine comparison primes.')
    print('Exact integer multiplication verifies the cube root of the quotient, bit length',bits)
if __name__=='__main__':run()
