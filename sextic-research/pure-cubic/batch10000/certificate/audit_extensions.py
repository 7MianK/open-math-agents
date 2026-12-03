"""Cross-check the nonsplit field calculations in an independent power basis."""
from itertools import product
from verify_batch import read, update, normsplit, mixed, wild3, GENERATORS

def fmul(x,y,p):
    a,b=x;c,d=y
    return ((a*c-b*d)%p,(a*d+b*c-b*d)%p)

def fpow(x,n,p):
    total=(1,0)
    while n:
        if n&1:total=fmul(total,x,p)
        x=fmul(x,x,p);n//=2
    return total

def sixth(z,w,p):
    return pow(z%p,(p-1)//2,p),fpow(w,(p*p-1)//6,p)

def at(f,q,p):
    a,b,c=f;q2=q*q%p
    return sixth((a+b*q+c*q2)%p,((a-c*q2)%p,(b*q-c*q2)%p),p)

def test(G,p,N,root,live):
    q=pow(65,pow(3,-1,p-1),p)
    assert pow(q,3,p)==65%p
    if root is not None:assert q==root
    g=[at(f,q,p) for f in G]
    if any((a==0 and (root is None or i!=0)) or b==(0,0) for i,(a,b) in enumerate(g)):return live
    if root is not None:
        ok={(0,sixth(0,(-q,q),p)[1])}
    else:
        square={i*i%p for i in range(p)}
        ok=set()
        for s in [None]+list(square):
            if s is not None and (s**3+65)*N%p not in square:continue
            if s is None and N%p not in square:continue
            ok.add(sixth(1,(1,0),p) if s is None else sixth(s+q,(s,q),p))
    keep=[]
    for T in live:
        a,b=g[0]
        for exponent,(v,w) in zip(T,g[1:]):
            a=a*pow(v,exponent,p)%p;b=fmul(b,fpow(w,exponent,p),p)
        if (a,b) in ok or (0,b) in ok:keep.append(T)
    return keep


def mul(a,b,m):
    x,y,z=a;u,v,w=b
    return ((x*u+65*(y*w+z*v))%m,(x*v+y*u+65*z*w)%m,(x*w+y*v+z*u)%m)
def mpow(a,b,m):
    x=(1,0,0)
    while b:
        if b&1:x=mul(x,a,m)
        a=mul(a,a,m);b//=2
    return x
def at3(delta,live,N,e):
    m=3**e; gens=[(-1,1,0),mpow((22,1,1),2,m),(-4,1,0)]
    units={mpow(t,6,m) for t in product(range(m),repeat=3) if (t[0]-t[1]+t[2])%3}
    sixth={pow(t,6,m) for t in range(m)}
    possible={(u*u%m,v*v%m,0) for u in range(m) for v in range(0,m,3) if u%3 and (pow(u,6,m)+65*pow(v,6,m))*pow(N,-1,m)%m in sixth}
    out=[]
    for row in live:
        r=tuple(delta)
        for gen,k in zip(gens,row):r=mul(r,mpow(gen,k,m),m)
        if possible.intersection(mul(r,g,m) for g in units):out.append(row)
    return out

def main():
    checked=wild=0
    for seed,representatives,route in zip(read("seeds.jsonl"),read("twists.jsonl"),read("routes.jsonl"),strict=True):
        F,A,_,N,fac,_=seed
        primes=[p for p,e in fac]
        for (roots,delta),places in zip(representatives[-1],route[-1],strict=True):
            if not any(p%3==2 for p in places) and (F,A) not in [(299,84),(6121,1764),(9229,378),(9439,1890)]:continue
            live=list(product(range(6),range(3),range(6)))
            G=[delta,*GENERATORS]
            for p in places:
                r=roots[primes.index(p)] if p in primes else None
                if p%3==2:
                    a=mixed(p,N,r,G,live);b=test(G,p,N,r,live)
                    assert a==b
                    live=b;checked+=1
                elif r is not None:live=normsplit(p,r,G,live)
                else:live=update(65,N,p,primes,roots,G,live)
            if live:
                assert (F,A) in [(299,84),(6121,1764),(9229,378),(9439,1890)]
                for e in [1,2]:
                    a=at3(delta,live,N,e);b=wild3(delta,live,N,3**e)
                    assert a==b
                    live=b;wild+=1
            assert not live
    print("Mixed-field comparisons agree at",checked,"allocated steps.")
    print("Ramified-ring comparisons agree at",wild,"allocated steps.")
if __name__=="__main__":main()
