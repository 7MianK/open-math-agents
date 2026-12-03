"""Replay full local certificates and the independent two-descent parity contradiction."""
from pathlib import Path
from places import polys,kth,sqr_at
from target import seeds, gp_run, pdir
from multiples import add
import json,sympy,math

rows=[(1,7,6,8,19),(2,330,7,207,17),(2,420,137,207,11),(2,420,137,266,11),(2,132,103,71,None),(2,132,103,193,None)]
for d,a,b,i,p0 in rows:
    N,factors,exps=seeds[i]
    A=9*d*a*a; B=6*d*a**4; C=A*d*(a**6+32*b**6)
    cert={int(key):val for key,val in json.loads((pdir/f'everywhere-{d}-{a}-{b}-{i}.json').read_text()).items()}
    m=b**6
    pieces=[2,3,d,a,b,a**6+32*m,a**12-11*a**6*m-m*m,2*a**6+m]
    bad={int(q) for u in pieces for q in sympy.factorint(abs(u))}|set(factors)
    assert gp_run([f'P={sorted(bad)}; print(sum(j=1,#P,isprime(P[j])));'])==[len(bad)]
    assert math.prod(q**e for q,e in zip(factors,exps))==N
    assert set(cert)==bad|set(sympy.primerange(2,3845))
    for p,w in cert.items():
        if w[0]=='zero':
            r=w[1]; f,g=polys(d,a,b,r,1)
            deriv=6*r*(r**4+10*a*a*r*r+5*a**4)
            assert f%p==0 and (g*deriv)%p and kth(g,1,p,2)
        else:
            assert sqr_at(d,a,b,N,*w,p)
    if p0 is None:
        print((d,a,b,i),'verified',len(cert),'finite local places; separate rank-zero quotient in alt-cert.gp')
        continue
    p=p0
    # The four rank certificates show that x-square class determines Q mod 2E.
    if d==1:
        P=None
    else:
        P=(4147783200,4849763406364800) if a==330 else (33034780800,40490026084569600)
        P=tuple(t%p for t in P)
    FF={None}|{(x,y) for x in range(p) for y in range(p) if (y*y-x*(x*x+B*x+C))%p==0}
    coset={add(P,add(Q,Q,B,C,p),B,C,p) for Q in FF}
    sixth={32*N*pow(v,6,p)%p for v in range(p)}
    admissible=set()
    for Q in FF:
        if Q is None: f=1
        else:
            u=Q[0]*pow(A,-1,p)%p
            f=(a*a+u)*(a**4+14*a*a*u+u*u)+32*b**6
        if f%p in sixth:admissible.add(Q)
    assert not coset&admissible
    print((d,a,b,i),'verified',len(cert),'finite local places; quotient prime/order/coset/sextic count:',p,len(FF),len(coset),len(admissible))
