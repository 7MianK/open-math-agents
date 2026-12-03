"""Joint sixth-power labels of the three pair sums, including affine and infinity directions."""
from functools import cache
from itertools import permutations
from math import prod
from sympy import factorint,primerange,primitive_root
import json,sys

def squarefree(x):
    return prod(p for p,e in factorint(x).items() if e%2)

def labels(k,allowed=None,physical=True):
    rows={(1,1,1)}
    for p,e in factorint(k).items():
        p,e=int(p),int(e)
        if physical and p in (2,3,7):
            choices=set(permutations([p**(e%6),1,1]))
        else:
            choices=[(p**(i%6),p**(j%6),p**((e-i-j)%6)) for i in range(e+1) for j in range(e-i+1)]
        rows={tuple(sorted((a*d,b*f,c*g))) for a,b,c in rows for d,f,g in choices}
    if allowed is not None:
        squares={a:squarefree(a) for row in rows for a in row}
        rows={row for row in rows if tuple(sorted(squares[a] for a in row)) in allowed}
    return rows

@cache
def table(p):
    gen=int(primitive_root(p))
    logs={pow(gen,j,p):j%6 for j in range(p-1)}
    roots={i*i%p:i for i in range(p)}
    return logs,roots

def orbit(row):
    return min(tuple(sorted((v+i)%6 for v in row)) for i in (0,2,4))

def local(n,k,m,p):
    L,R=table(p)
    inv2=pow(2,-1,p);n%=p;m%=p;k%=p
    ok=set()
    for x in R:
        s=(n-x)%p
        if s:
            yz=(s**3-m+x**3)*pow(3*s,-1,p)%p
            disc=(s*s-4*yz)%p
            if disc not in R:continue
            y=(s+R[disc])*inv2%p
            possible=[(y,(s-y)%p)]
        else:
            if (m-x**3)%p:continue
            possible=[(y,(-y)%p) for y in R]
        for y,z in possible:
            if y not in R or z not in R:continue
            pair=[(n-x)%p,(n-y)%p,(n-z)%p]
            assert prod(pair)%p==k
            ok.add(orbit([L[w] for w in pair]))
    if p%4==1:
        # at t=0 two unit pair sums have leading terms e^2 and -e^2.
        # remove the p^(6v_p(t)) from the third; its unit is forced up to a sixth power.
        for a in (0,2,4):
            b=(a+L[p-1])%6
            ok.add(orbit([a,b,(L[k]-a-b)%6]))
    return ok

def run(n,k,m,allowed=None,physical=True,top=400):
    rows=labels(k,allowed,physical);history=[['initial',len(rows)]]
    for p in primerange(7,top+1):
        if p%6!=1 or k%p==0:continue
        ok=local(n,k,m,p);logs,_=table(p)
        cached={a:logs[a%p] for row in rows for a in row}
        kept={row for row in rows if orbit([cached[a] for a in row]) in ok}
        if len(kept)!=len(rows):history.append([p,len(kept)])
        rows=kept
        if not rows:break
    return history,sorted(rows)

def target(f,c,allowed,top):
    n=f*f+c*c;k=c*c*(f**4+f*f*c*c+c**4);m=f**6-2*c**6
    return run(n,k,m,allowed,True,top)
if __name__=='__main__':
    f,c,top=map(int,sys.argv[1:4])
    allowed={tuple(sorted(map(int,s.split(',')))) for s in sys.argv[4:]} or None
    print(json.dumps(target(f,c,allowed,top)))
