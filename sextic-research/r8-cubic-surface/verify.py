"""Replay finite projective nonexistence by eliminating one square coordinate."""
import json
from math import isqrt
from pathlib import Path


def check(h, reason):
    if not h:
        raise ValueError(reason)


def v(n,p):
    k=0
    while n%p==0:
        n//=p
        k+=1
    return k


def split_inert_prime(n):
    p=2
    while p*p<=n:
        if n%p==0:
            k=v(n,p)
            if p>7 and p%4==3 and k%6:
                return p
            n//=p**k
        p=3 if p==2 else p+2
    return n if n>7 and n%4==3 else None


def check_projective(f,a,b,n,p):
    sq={x*x%p for x in range(p)}
    coeff=[x**4%p for x in (f,a,b)]
    index=next(i for i,c in enumerate(coeff) if c)
    coeff[0], coeff[index] = coeff[index], coeff[0]
    inv=pow(coeff[0],-1,p)
    for w in (0,1):
        for y in sq:
            for z in sq:
                x=(42**4*n*w-coeff[1]*y-coeff[2]*z)*inv%p
                if x in sq and (x**3+y**3+z**3-n*w)%p==0 and any((x,y,z,w)):
                    return False
    return True


def check_ramified(f,a,b,n,p):
    P=[i%p for i in (f*f,-a*a,-b*b)]
    # Explicit third intersection in the diagonal Fermat model.
    Q=[P[i]*(P[(i+1)%3]**3-P[(i+2)%3]**3)%p for i in range(3)]
    for pt in (P,Q):
        check(any(pt) and not sum(x**3 for x in pt)%p, 'Fermat intersection')
        check(not sum(x*x*y for x,y in zip(P,pt))%p, 'tangent membership')
        check(len({pow(x,(p-1)//2,p) for x in pt if x})==2, 'quadratic obstruction')
    return n%p==0 and v(n,p)%6!=0


def main():
    here=Path(__file__).parent
    rows=json.loads((here.parent/'two-linear/five-million.json').read_text())['rows']
    cert=json.loads((here/'tangent-results.json').read_text())
    by_key={row[0]:row for row in rows}
    check(len(by_key)==437,'duplicate F values')
    seen=set()
    for f,kind,p in cert['certificates']:
        check(f not in seen,'duplicate certificate')
        seen.add(f)
        _,a,b,n=by_key[f]
        check(all(p%k for k in range(2,isqrt(p)+1)),'nonprime witness')
        if kind=='marked':
            check(p in (2,3,7) and (n//p**(6*(v(n,p)//6)))%{2:8,3:9,7:7}[p]!=1,'marked')
        elif kind=='projective':
            check(check_projective(f,a,b,n,p),'projective')
        elif kind=='ramified':
            check(check_ramified(f,a,b,n,p),'ramified')
        else:
            raise ValueError(kind)
    check(set(by_key)-seen=={615313},'final coverage')
    count=sum(bool(split_inert_prime(a) or split_inert_prime(b)) for f,a,b,n in rows)
    check(count==241,'inert divisor criterion')
    print('436/437 projective tangent-plane exclusions verified independently.')
    print('The inert-divisor criterion alone excludes 241 tangent planes.')
    f,a,b,_=by_key[615313]
    P=(f*f,-a*a,-b*b)
    for m in range(25):
        for n in range(25):
            if m%5==n%5==0:
                continue
            x,y,z=P
            D=(-(m*y**3+n*z**3),m*x*x*y,n*x*x*z)
            G=sum(d**3 for d in D)
            J=3*sum(u*d*d for u,d in zip(P,D))
            H=[(G*u-J*d)%25 for u,d in zip(P,D)]+[G%25]
            check(any(c%5 for c in H) and any(c in (5,10,15,20) for c in H),
                  'last tangent parameter parity')
    print('F=615313 excluded via all primitive tangent directions modulo 25.')
    print('All 437 signed-seed tangent planes exclude a positive rational square lift.')


if __name__=='__main__':
    main()
