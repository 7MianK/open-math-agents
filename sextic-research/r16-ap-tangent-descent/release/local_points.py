from math import gcd
from sympy import symbols,Poly,discriminant,resultant,factorint,primerange
from itertools import combinations
from functools import reduce
import json
from pathlib import Path

t=symbols('t')
base=(4,5,3);P=tuple(i*i for i in base)
signs=(-1,1,-1)
D=(-P[1]**2*t-P[2]**2,P[0]**2*t,P[0]**2)
ss=sum(P[i]*D[i]**2 for i in range(3));V=sum(v**3 for v in D)
G=[Poly(P[i]*V-3*ss*D[i],t)for i in range(3)]+[Poly(V,t)]
content=reduce(gcd,(int(g.content())for g in G))
co=[[int(v)//content for v in g.all_coeffs()]for g in G]
G=[Poly.from_list(a,t)for a in co]
bad=set([2])
for a in G:bad.update(factorint(abs(int(discriminant(a,t)))))
for a,b in combinations(G,2):bad.update(factorint(abs(int(resultant(a,b,t)))))
def pol(c,e,f):
    return ((c[0]*e+c[1]*f)*e+c[2]*f*f)*e+c[3]*f**3
def local_square(i,p):
    if not i:return False
    v=0
    while i%p==0:v+=1;i//=p
    return v%2==0 and (i%8==1 if p==2 else pow(i%p,(p-1)//2,p)==1)
def test(e,f,p):
    v=[pol(c,e,f) for c in co]
    return all(local_square(s*a*v[-1],p)for s,a in zip(signs,v))
def search(p):
    if p in (2,23):
        e={2:25631,23:999}[p]
        assert test(e,1,p)
        return e,1
    for n in range(p):
        for e,f in [(n,1),(1,p*n)]:
            if test(e,f,p):return e,f
    if p in [2,3,5,7] or p in bad:
        for n in range(p,min(p**6,300000)):
            for e,f in [(n,1),(1,p*n)]:
                if test(e,f,p):return e,f
    return None
if __name__=='__main__':
    print('degrees', [a.degree()for a in G],'bad',sorted(bad),'coefficients',co,flush=True)
    tests={};missing=[]
    for p in sorted(set(primerange(2,1200))|bad):
        x=search(p)
        if not x:print('missing',p,flush=True);missing.append(p)
        else:tests[p]=x
    for den in range(1,10):
        for num in range(-100,101):
            if gcd(den,num)!=1:continue
            vv=[pol(c,num,den)for c in co]
            if all(s*a*vv[-1]>0 for s,a in zip(signs,vv)):
                real=[num,den];break
        else:continue
        break
    Path('first-local.json').write_text(json.dumps(dict(base=base,signs=signs,forms=co,bad=sorted(bad),witnesses=tests,missing=missing,real=real))+'\n')
    print('tested',len(tests),'missing',missing,'real',real)
