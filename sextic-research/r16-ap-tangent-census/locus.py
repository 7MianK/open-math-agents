from collections import deque
from math import gcd
from functools import reduce
from pathlib import Path
import json,sympy as s
t=s.symbols("t")
def forms(z,d,idx):
    b=[z-d,z,z+d];k=next(i for i,v in enumerate(b)if gcd(v,21)==1);order=[(k+j)%3 for j in range(3)];b=[b[i] for i in order]
    P=[u*u for u in b];D=[-P[1]**2*t-P[2]**2,P[0]**2*t,P[0]**2];ss=sum(p*u**2 for p,u in zip(P,D));hh=sum(u**3 for u in D);pol=[s.Poly(p*hh-3*ss*u,t)for p,u in zip(P,D)]+[s.Poly(hh,t)]
    c=reduce(gcd,(int(v.content()) for v in pol));G=[tuple((1 if i==3 or order[i]==idx else -1)*int(u)//c for u in v.all_coeffs())for i,v in enumerate(pol)]
    return b,order.index(idx),G
def va(a,p):
    if not a:return 1000000
    n=0
    while a%p==0:n+=1;a//=p
    return n
def squareclass(a,p):
    if not a:return None
    n=va(a,p);u=a//p**n
    return n%2,(u%8 if p==2 else pow(u,(p-1)//2,p))
def visit(G,p,maxnodes=500000):
    # Cover the reciprocal chart and the p finite residue classes.
    # Large primes are scanned lazily in low affine residues.
    work=deque([(t,1,False)for t in range(min(p,101))]+[(0,1,True)])
    late=101; cnt=0;deep=0
    while work or late<p:
        if not work:
            if late>=p:break
            work.extend((t,1,False) for t in range(late,min(p,late+1000)));late+=1000
        r,n,rev=work.popleft();cnt+=1;deep=max(deep,n)
        if cnt>maxnodes:return 'undecided',n,cnt
        fixed=set();allc=set();diff=0
        for g in G:
            a,b,c,d=g[::-1] if rev else g
            f=((a*r+b)*r+c)*r+d
            u=squareclass(f,p);allc.add(u)
            if u is not None:
                v=va(f,p);delta=min(va(3*a*r*r+2*b*r+c,p)+n,va(3*a*r+b,p)+2*n,va(a,p)+3*n)
                if delta>=v+(3 if p==2 else 1):
                    fixed.add(u)
                    if len(fixed)>1:diff=1;break
        if diff:continue
        if len(allc)==1 and None not in allc:return ([1,r] if rev else [r,1]),n,cnt
        if len(work)+p>maxnodes:return 'undecided',n,cnt
        work.extend((r+j*p**n,n+1,rev)for j in range(p))
    return None,deep,cnt
if __name__=='__main__':
    for z,d,possible in json.loads(Path('two.json').read_text()):
        for j in possible:
            b,pos,G=forms(z,d,j);record={};real=False
            for p in list(s.primerange(2,1200)):
                x,n,c=visit(G,p);record[p]=(x,n,c)
                if x is None:break
            print(json.dumps(dict(z=z,d=d,j=j,ordered=b,positive=pos,bad=[p for p,v in record.items()if v[0] is None],unknown=[p for p,v in record.items()if v[0]=='undecided'],tested=len(record),local=record)),flush=True)
